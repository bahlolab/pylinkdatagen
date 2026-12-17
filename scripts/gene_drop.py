#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2", "polars>=1", "cyvcf2>=0.30", "scipy>=1.11", "pylinkdatagen"]
#
# [tool.uv.sources]
# pylinkdatagen = { path = "..", editable = true }
# ///
"""Gene-drop simulation of false exclusion, false positives and fault detection.

Founder haplotypes from a phased panel are dropped through family pedigrees with a
genetic map, written as a VCF with genotype errors and missing calls, and run through
`linkdatagen run` and the MERLIN scripts it writes. The simulation does not use the
Perl. Four steps, each a subcommand (the sbatch script `annotation/gene_drop.sbatch`
runs them on a cluster; `scripts/gene_drop.md` explains the design):

  gene_drop.py prepare --chrom 22 --panel-template '/p/panel.chr{chrom}.vcf.gz' \\
      --samples samples.txt --annotation annot.tsv.gz --out DIR
  gene_drop.py plan --out DIR/plan.tsv
  gene_drop.py run --data DIR --plan DIR/plan.tsv --first 0 --count 10 --out DIR
  gene_drop.py report --results DIR/results --plan DIR/plan.tsv --out DIR/report

`prepare` reads one chromosome of the panel at the annotation's sites and keeps the
haplotypes of unrelated samples of one population. `plan` lists the units of work,
each one replicate on one chromosome. `run` does the units from `--first` for
`--count` rows. `report` is `gene_drop_report.py`.
"""

import argparse
import gzip
import io
import json
import os
import shutil
import subprocess
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import gene_drop_report
import gene_drop_sim as sim
import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import (
    AUTOSOMES,
    AUTOSOMES_AND_X,
    CHROMOSOME_LENGTHS,
    PSEUDOAUTOSOMAL,
)

STEM = "gd"
"""The pedigree file stem, so MERLIN files are named `merlin_<chr>_gd.*`."""
DISEASE_FREQ = 0.001
FULL_PENETRANCE_FLOOR = 0.0001
"""The phenocopy value of the fully penetrant models (the README's Rare_* lines)."""
LOCUS_FRACTION = (0.1, 0.9)
"""A planted locus lies in this fraction of the chromosome's genetic length."""
NEAR_LOCUS_CM = 1.0
"""A LOD at the locus is read from a grid point within this many cM of it."""
NPL_ANALYSIS = "Pairs"
THIN = 10
"""Fault runs keep every THIN-th annotation site, to keep a genome-wide run short."""
BASE_ERRORS = (3e-4, 0.01)
NOISY_ERRORS = (1.4e-3, 0.05)
"""Genotype error and missing-call rates per genotype: the base and the noisy settings."""


@dataclass(frozen=True)
class Scenario:
    """One simulated design: a family, a model and a data-quality setting."""

    name: str
    family: str
    kind: str
    """`alt` (planted locus), `null` (no locus) or `fault` (null with planted faults)."""
    penetrance: float
    phenocopy: float
    error_rate: float
    missing_rate: float
    reps: int

    @property
    def mode(self) -> sim.Mode:
        return sim.FAMILIES[self.family].mode


def _alt(family: str, pen: float, pheno: float, noisy: bool, reps: int) -> Scenario:
    errors = NOISY_ERRORS if noisy else BASE_ERRORS
    tag = f"{family}_p{round(pen * 10):02d}_f{round(pheno * 100):02d}"
    return Scenario(
        tag + ("_noisy" if noisy else ""), family, "alt", pen, pheno, *errors, reps
    )


ALT_REPS, NULL_REPS, FAULT_REPS = 200, 100, 30
"""Default replicates per alternative scenario, per null family and per fault design."""

SCENARIOS: tuple[Scenario, ...] = (
    _alt("dom3g", 0.9, 0.01, False, ALT_REPS),
    _alt("dom3g", 0.9, 0.05, False, ALT_REPS),
    _alt("dom3g", 0.7, 0.01, False, ALT_REPS),
    _alt("dom3g", 0.7, 0.05, False, ALT_REPS),
    _alt("dom3g", 0.9, 0.01, True, ALT_REPS),
    _alt("dom3g", 0.7, 0.05, True, ALT_REPS),
    _alt("nuc", 0.9, 0.01, False, ALT_REPS),
    _alt("nuc", 0.7, 0.05, False, ALT_REPS),
    _alt("cousin", 0.9, 0.01, False, ALT_REPS),
    _alt("cousin", 0.7, 0.05, False, ALT_REPS),
    _alt("cousin", 0.9, 0.01, True, ALT_REPS),
    Scenario("null_dom3g", "dom3g", "null", 0.9, 0.01, *BASE_ERRORS, NULL_REPS),
    Scenario("null_nuc", "nuc", "null", 0.9, 0.01, *BASE_ERRORS, NULL_REPS),
    Scenario("null_cousin", "cousin", "null", 0.9, 0.01, *BASE_ERRORS, NULL_REPS),
    Scenario("fault_dom3g", "dom3g", "fault", 0.9, 0.01, *BASE_ERRORS, FAULT_REPS),
    # Appended last so that the plan rows of the scenarios above keep their order.
    _alt("dom4g", 0.9, 0.01, False, ALT_REPS),
    _alt("dom4g", 0.9, 0.05, False, ALT_REPS),
    _alt("dom4g", 0.7, 0.01, False, ALT_REPS),
    _alt("dom4g", 0.7, 0.05, False, ALT_REPS),
    Scenario("null_dom4g", "dom4g", "null", 0.9, 0.01, *BASE_ERRORS, NULL_REPS),
)
"""Scenarios. A null scenario is analysed under the model of the alt scenario with
the same family and penetrance 0.9 with phenocopy 0.01."""

BY_NAME = {s.name: s for s in SCENARIOS}


# --- plan ---------------------------------------------------------------------------


def locus_chromosome(scenario: Scenario, rep: int) -> str:
    """The autosome carrying the planted locus, rotating through 1 to 22."""
    shift = sim.seed_sequence(scenario.name).generate_state(1)[0] % len(AUTOSOMES)
    return AUTOSOMES[(rep + int(shift)) % len(AUTOSOMES)]


def build_plan(
    scenarios: Sequence[Scenario] = SCENARIOS, reps: dict[str, int] | None = None
) -> pl.DataFrame:
    """The units of work: columns `scenario`, `rep` and `chrom`.

    An alt replicate runs on its locus chromosome, a null replicate on each of the
    22 autosomes and X, and a fault replicate once for all chromosomes (`all`).
    """
    reps = reps or {}
    rows: list[tuple[str, int, str]] = []
    for s in scenarios:
        for rep in range(reps.get(s.name, s.reps)):
            if s.kind == "alt":
                rows.append((s.name, rep, locus_chromosome(s, rep)))
            elif s.kind == "null":
                rows.extend((s.name, rep, c) for c in AUTOSOMES_AND_X)
            else:
                rows.append((s.name, rep, "all"))
    return pl.DataFrame(
        rows,
        schema={"scenario": pl.String, "rep": pl.Int64, "chrom": pl.String},
        orient="row",
    )


# --- prepare ------------------------------------------------------------------------

ABSENT = {"", "0", ".", "NA", "na"}


def read_sample_table(
    path: Path, population: str, females_only: bool = False
) -> list[str]:
    """Unrelated samples of one population from a 1000 Genomes style table.

    The header names the columns; `SampleID`, `Population`, `FatherID`, `MotherID`
    and `Sex` are recognised in any case, and a table without parent columns counts
    every sample as unrelated. A sample is unrelated when both parents are absent.
    """
    lines = [ln.split() for ln in path.read_text().splitlines() if ln.strip()]
    header = [h.lower().lstrip("#") for h in lines[0]]

    def col(*names: str) -> int | None:
        return next((header.index(n) for n in names if n in header), None)

    sample, pop = col("sampleid", "sample", "iid"), col("population", "pop")
    father, mother = col("fatherid", "father", "pat"), col("motherid", "mother", "mat")
    sex = col("sex", "gender")
    if sample is None or pop is None:
        raise SystemExit(f"{path}: need a sample and a population column")
    if females_only and sex is None:
        raise SystemExit(f"{path}: chromosome X needs a sex column")
    keep = []
    for row in lines[1:]:
        if row[pop] != population:
            continue
        if father is not None and row[father] not in ABSENT:
            continue
        if mother is not None and row[mother] not in ABSENT:
            continue
        if females_only and sex is not None and row[sex].lower() not in {"2", "female"}:
            continue
        keep.append(row[sample])
    return keep


def read_annotation_rows(path: Path, chrom: str) -> tuple[list[str], list[str]]:
    """The header lines and the data lines of one chromosome, as text."""
    header: list[str] = []
    rows: list[str] = []
    opener = gzip.open if path.suffix == ".gz" else open
    prefix = f"{chrom}\t"
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                header.append(line)
            elif line.startswith(prefix):
                rows.append(line)
    return header, rows


def annotation_frame(header: list[str], rows: list[str]) -> pl.DataFrame:
    """Parse data lines using the `#`-prefixed column line of the header."""
    names = header[-1][1:].rstrip("\n").split("\t")
    return pl.read_csv(
        io.StringIO("".join(rows)),
        separator="\t",
        has_header=False,
        new_columns=names,
        infer_schema=False,
    )


def site_maps(
    frame: pl.DataFrame,
    mat: pl.DataFrame | None = None,
    pat: pl.DataFrame | None = None,
    chrom: str = "1",
) -> sim.Maps:
    """Male, female and average positions (cM) of the sites.

    Explicit maps (Eagle tables filtered to the chromosome) win, then the
    annotation's `cm_male` and `cm_female` columns, then the average `cm` for both.
    A column with any `NA` is not used. On X a male passes his X whole, so the male
    map is never read and equals the female one.
    """
    pos = frame["pos"].cast(pl.Int64).to_numpy()
    average = frame["cm"].cast(pl.Float64).to_numpy()

    def one(explicit: pl.DataFrame | None, column: str) -> np.ndarray:
        if explicit is not None:
            from pylinkdatagen.resources.build import interpolate

            cm = interpolate(pos, explicit["pos"].to_numpy(), explicit["cm"].to_numpy())
        else:
            cm = average
            if column in frame.columns:
                values = frame[column].cast(pl.Float64, strict=False)
                if values.null_count() == 0:
                    cm = values.to_numpy()
        return np.maximum.accumulate(cm)

    female = one(mat, "cm_female")
    male = female if chrom == "X" else one(pat, "cm_male")
    return sim.Maps(male=male, female=female, average=average)


def read_panel_haplotypes(
    path: Path, samples: list[str], sites: dict[tuple[int, str, str], int]
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Alternate-allele haplotypes at the annotation sites the panel has.

    Returns the matrix (two rows per sample, a column per found site), the annotation
    row of each column and the samples in the order the panel gave them. Multiallelic
    records are skipped, as the annotation drops them.
    """
    from cyvcf2 import VCF

    vcf = VCF(str(path), samples=samples)
    columns, found = [], []
    for v in vcf:
        if len(v.ALT) != 1:
            continue
        row = sites.get((v.POS, v.REF, v.ALT[0]))
        if row is None:
            continue
        gt = v.genotype.array()
        columns.append(np.stack([gt[:, 0], gt[:, 1]], axis=1).reshape(-1) == 1)
        found.append(row)
    if not columns:
        raise SystemExit(f"{path}: no record matches an annotation site")
    haps = np.stack(columns, axis=1).astype(np.int8)
    order = np.argsort(found)
    return haps[:, order], np.asarray(found)[order], list(vcf.samples)


def drop_pseudoautosomal(frame: pl.DataFrame) -> pl.DataFrame:
    """Remove X sites in the GRCh38 pseudoautosomal regions."""
    pos = pl.col("pos").cast(pl.Int64)
    keep = pl.lit(True)
    for start, end in PSEUDOAUTOSOMAL["GRCh38"]:
        keep &= ~pos.is_between(start, end)
    return frame.filter(keep)


def panel_path(args: argparse.Namespace, chrom: str) -> Path:
    """The panel file of a chromosome; X has its own path (its name differs)."""
    if chrom == "X":
        if not args.panel_x:
            raise SystemExit("chromosome X needs --panel-x (its file name differs)")
        return Path(args.panel_x)
    return Path(str(args.panel_template).format(chrom=chrom))


def explicit_maps(
    args: argparse.Namespace, chrom: str
) -> tuple[pl.DataFrame | None, pl.DataFrame | None]:
    """The maternal and paternal maps of one chromosome, when both are given.

    The paternal deCODE map has no X and a male X does not recombine, so X reads
    only the maternal map.
    """
    if bool(args.map_mat) != bool(args.map_pat):
        raise SystemExit("give both --map-mat and --map-pat, or neither")
    if not (args.map_mat and args.map_pat):
        return None, None
    from pylinkdatagen.resources.build import read_eagle_map

    def one(path: Path) -> pl.DataFrame:
        return read_eagle_map(path).filter(pl.col("chrom") == chrom)

    return one(args.map_mat), None if chrom == "X" else one(args.map_pat)


def prepare(args: argparse.Namespace) -> None:
    """Write one chromosome's founder haplotypes and annotation subset."""
    chrom = args.chrom
    header, rows = read_annotation_rows(args.annotation, chrom)
    if not rows:
        raise SystemExit(f"{args.annotation}: no rows for chromosome {chrom}")
    frame = annotation_frame(header, rows).with_row_index("line")
    if chrom == "X":
        frame = drop_pseudoautosomal(frame)
    samples = read_sample_table(args.samples, args.population, chrom == "X")
    rng = np.random.default_rng(sim.seed_sequence("prepare", chrom, args.population))
    if len(samples) > args.max_samples:
        samples = sorted(rng.choice(samples, args.max_samples, replace=False).tolist())
    sites = {
        (int(p), r, a): int(i)
        for i, p, r, a in zip(
            range(frame.height), frame["pos"], frame["ref"], frame["alt"]
        )
    }
    path = panel_path(args, chrom)
    haps, found, used = read_panel_haplotypes(path, samples, sites)
    frame = frame[found]
    maps = site_maps(frame, *explicit_maps(args, chrom), chrom=chrom)
    out = args.out
    (out / "hap").mkdir(parents=True, exist_ok=True)
    (out / "annot").mkdir(exist_ok=True)
    np.savez_compressed(
        out / "hap" / f"chr{chrom}.npz",
        pos=frame["pos"].cast(pl.Int64).to_numpy(),
        ref=frame["ref"].to_numpy().astype(str),
        alt=frame["alt"].to_numpy().astype(str),
        male=maps.male,
        female=maps.female,
        average=maps.average,
        haps=haps,
        samples=np.array(used),
    )
    kept = {int(i) for i in frame["line"]}
    with gzip.open(out / "annot" / f"chr{chrom}.tsv.gz", "wt") as handle:
        handle.writelines(header)
        handle.writelines(r for i, r in enumerate(rows) if i in kept)
    print(
        f"chr{chrom}: {frame.height} sites, {len(used)} samples, "
        f"{haps.shape[0]} haplotypes",
        file=sys.stderr,
    )


# --- simulate -----------------------------------------------------------------------


@dataclass(frozen=True)
class ChromData:
    """One chromosome's sites, maps and founder haplotype pool."""

    chrom: str
    pos: np.ndarray
    ref: np.ndarray
    alt: np.ndarray
    maps: sim.Maps
    panel: np.ndarray

    def thinned(self, step: int) -> "ChromData":
        """Every `step`-th site."""
        s = slice(None, None, step)
        maps = sim.Maps(self.maps.male[s], self.maps.female[s], self.maps.average[s])
        return ChromData(
            self.chrom, self.pos[s], self.ref[s], self.alt[s], maps, self.panel[:, s]
        )


def load_chrom(data: Path, chrom: str) -> ChromData:
    with np.load(data / "hap" / f"chr{chrom}.npz") as z:
        maps = sim.Maps(z["male"], z["female"], z["average"])
        return ChromData(chrom, z["pos"], z["ref"], z["alt"], maps, z["haps"])


@dataclass(frozen=True)
class Replicate:
    """One simulated replicate on one chromosome."""

    codes: dict[str, np.ndarray]
    """Alternate-allele count per typed member and site; -1 is missing."""
    status: dict[str, int]
    locus: int | None
    crossovers: int


def simulate_replicate(
    scenario: Scenario, rep: int, data: ChromData, stream: str = ""
) -> Replicate:
    """Gene-drop one replicate: inheritance, affection, errors and missing calls."""
    family = sim.FAMILIES[scenario.family]
    chrom = data.chrom
    rng = np.random.default_rng(sim.seed_sequence(scenario.name, rep, chrom, stream))
    cm = data.maps.average
    locus_at: int | None = None
    if scenario.kind == "alt":
        low, high = LOCUS_FRACTION
        target = cm[0] + rng.uniform(low, high) * (cm[-1] - cm[0])
        locus_at = int(np.searchsorted(cm, target))
        trait = sim.Trait(scenario.penetrance, scenario.phenocopy)
        bits, status = sim.draw_planted_locus(rng, family, trait)
    else:
        bits = sim.draw_bits(rng, family, chrom)
        status = {
            m.iid: 2 if m.iid in family.template_affected else 1 for m in family.members
        }
    locus = locus_at if locus_at is not None else cm.size // 2
    haps, crossovers = sim.drop_chromosome(rng, family, chrom, data.maps, locus, bits)
    rows = sim.founder_rows(rng, family, chrom, data.panel.shape[0])
    codes = {}
    for m in family.members:
        if not m.typed:
            continue
        true = sim.genotype_codes(sim.alt_alleles(haps, rows, data.panel, m.iid))
        haploid = sim.n_haplotypes(m, chrom) == 1
        noisy = sim.add_genotype_errors(rng, true, haploid, scenario.error_rate)
        codes[m.iid] = sim.add_missing_calls(rng, noisy, scenario.missing_rate)
    return Replicate(codes, status, locus_at, crossovers)


def write_vcf(
    path: Path,
    family: sim.Family,
    blocks: list[tuple[ChromData, Replicate]],
    swap: bool = False,
) -> None:
    """Write the typed members' calls for the given chromosomes as a VCF."""
    samples = family.typed_ids()
    source = sim.swapped(samples, family.swap) if swap and family.swap else samples
    chroms = [d.chrom for d, _ in blocks]
    path.write_text(sim.vcf_header(samples, chroms, CHROMOSOME_LENGTHS["GRCh38"]))
    members = family.by_id()
    for data, rep in blocks:
        calls = [
            sim.call_strings(
                rep.codes[src], sim.n_haplotypes(members[src], data.chrom) == 1
            )
            for src in source
        ]
        sim.append_records(
            path, sim.vcf_records(data.chrom, data.pos, data.ref, data.alt, calls)
        )


# --- run linkdatagen and MERLIN -----------------------------------------------------


def run_linkdatagen(
    ped: Path,
    vcf: Path,
    annotation: Path,
    pop: str,
    out: Path,
    *,
    regions: str | None,
    checks: bool,
) -> dict:
    """Run `linkdatagen run` for MERLIN output; returns run.json. Logs go beside `out`."""
    cmd = [
        sys.executable,
        "-c",
        "from pylinkdatagen import main; main()",
        "run",
        "--ped", str(ped), "--vcf", str(vcf), "--annot", str(annotation),
        "--pop", pop, "--out", str(out), "--prog", "merlin",
        "--relatedness-check", "warn" if checks else "off",
        "--sex-check", "warn" if checks else "off",
    ]  # fmt: skip
    if regions:
        cmd += ["--regions", regions]
    with open(out.with_suffix(".log"), "w") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    return json.loads((out / "run.json").read_text())


def merlin_program(chrom: str) -> str:
    return "minx" if chrom == "X" else "merlin"


def chrom_number(chrom: str) -> str:
    """The number MERLIN files use for a chromosome (X is 23)."""
    return "23" if chrom == "X" else chrom


def model_table(scenario: Scenario) -> str:
    """`param.tbl` with the true model and the fully penetrant model."""
    pen = sim.penetrances(scenario.mode, scenario.penetrance, scenario.phenocopy)
    full = {"dominant": (FULL_PENETRANCE_FLOOR, 1.0, 1.0)}.get(
        scenario.mode, (FULL_PENETRANCE_FLOOR, FULL_PENETRANCE_FLOOR, 1.0)
    )
    return "".join(
        f"Disease\t{DISEASE_FREQ}\t{','.join(f'{p:g}' for p in values)}\t{label}\n"
        for label, values in (("true", pen), ("full", full))
    )


def run_merlin_script(merlin_dir: Path, chrom: str, work: Path, models: str) -> Path:
    """Copy one chromosome's files, write `param.tbl` and run the generated script.

    Returns the folder holding the wiped files and the result tables.
    """
    work.mkdir(parents=True, exist_ok=True)
    number = chrom_number(chrom)
    for f in merlin_dir.glob(f"merlin_{number}_{STEM}.*"):
        shutil.copy(f, work)
    (work / "param.tbl").write_text(models)
    with open(work / "script.log", "w") as log:
        subprocess.run(
            ["bash", "-e", f"merlin_{number}_{STEM}.in"],
            cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True,
        )  # fmt: skip
    return work


def read_parametric(path: Path) -> pl.DataFrame:
    """MERLIN's parametric table as `cm`, `model` and `lod` (-inf kept)."""
    frame = pl.read_csv(path, separator="\t", infer_schema=False)
    return frame.select(
        cm=pl.col("POS").cast(pl.Float64, strict=False) * 100,
        model=pl.col("MODEL"),
        lod=pl.col("LOD").cast(pl.Float64, strict=False),
    ).drop_nulls("cm")


def read_npl(path: Path) -> pl.DataFrame:
    """The NPL pairs LOD from MERLIN's nonparametric table, as `cm` and `lod`.

    Unlike the parametric table, whose POS is in Morgans, this table's POS is
    already in cM and equals LABEL (checked against MERLIN 1.1.2 output).
    """
    frame = pl.read_csv(path, separator="\t", infer_schema=False)
    return (
        frame.filter(pl.col("ANALYSIS").str.contains(NPL_ANALYSIS))
        .select(
            cm=pl.col("POS").cast(pl.Float64, strict=False),
            lod=pl.col("LOD").cast(pl.Float64, strict=False),
        )
        .drop_nulls("cm")
    )


def curve_summary(
    curve: pl.DataFrame, locus_cm: float | None
) -> dict[str, float | None]:
    """LOD at the grid point nearest the locus, and the curve's maximum and where."""
    usable = curve.filter(pl.col("lod").is_not_nan() & pl.col("lod").is_not_null())
    out: dict[str, float | None] = {
        "lod_at_locus": None, "max_lod": None, "max_cm": None,
    }  # fmt: skip
    if usable.is_empty():
        return out
    best = usable.sort("lod", descending=True).row(0, named=True)
    out["max_lod"], out["max_cm"] = best["lod"], best["cm"]
    if locus_cm is not None:
        near = (
            usable.with_columns(d=(pl.col("cm") - locus_cm).abs())
            .sort("d")
            .row(0, named=True)
        )
        if near["d"] <= NEAR_LOCUS_CM:
            out["lod_at_locus"] = near["lod"]
    return out


def result_row(
    scenario: Scenario, rep: int, chrom: str, analysis: str,
    locus_cm: float | None, summary: dict[str, float | None],
) -> dict:  # fmt: skip
    return {
        "scenario": scenario.name, "family": scenario.family, "kind": scenario.kind,
        "rep": rep, "chrom": chrom, "analysis": analysis, "locus_cm": locus_cm,
        **summary, "n_reruns": None, "n_gt15": None, "n_gt3": None,
    }  # fmt: skip


def analysis_rows(
    scenario: Scenario, rep: int, chrom: str, folder: Path, locus_cm: float | None
) -> list[dict]:
    """Rows for the true model, the full-penetrance model and NPL."""
    stem = f"merlin_{chrom_number(chrom)}_{STEM}"
    parametric = read_parametric(folder / f"{stem}-parametric.tbl")
    rows = [
        result_row(
            scenario, rep, chrom, f"parametric_{model}", locus_cm,
            curve_summary(parametric.filter(pl.col("model") == model), locus_cm),
        )
        for model in ("true", "full")
    ]  # fmt: skip
    npl = read_npl(folder / f"{stem}-nonparametric.tbl")
    rows.append(
        result_row(
            scenario, rep, chrom, "npl_pairs", locus_cm, curve_summary(npl, locus_cm)
        )
    )
    return rows


def merlin_simulation_rows(
    scenario: Scenario, rep: int, chrom: str, folder: Path, reruns: int
) -> list[dict]:
    """`merlin --simulate` under no linkage: maximum LOD of each rerun, by model."""
    number = chrom_number(chrom)
    stem = f"merlin_{number}_{STEM}"
    sim_dir = folder / "simulate"
    sim_dir.mkdir()
    seed = int(
        sim.seed_sequence(scenario.name, rep, chrom, "merlin").generate_state(1)[0]
        % 10**6
    )
    cmd = [
        merlin_program(chrom),
        "-d", str(folder / f"{stem}.dat"), "-p", str(folder / f"{stem}.ped"),
        "-f", str(folder / f"{stem}.freq"), "-m", str(folder / f"{stem}.map"),
        "--model", str(folder / "param.tbl"), "--simulate", "--reruns", str(reruns),
        "-r", str(seed), "--founders", "--smallswap", "--megabytes:9999",
        "--grid", "0.3", "--tabulate",
    ]  # fmt: skip
    with open(sim_dir / "simulate.log", "w") as log:
        subprocess.run(
            cmd, cwd=sim_dir, stdout=log, stderr=subprocess.STDOUT, check=True
        )
    maxima: dict[str, list[float]] = {"true": [], "full": []}
    # MERLIN 1.1.2 writes one table per rerun (merlin-<seed>-<rerun>-parametric.tbl
    # from two reruns, merlin-parametric.tbl for one), each with every model.
    tables = sorted(sim_dir.glob("*-parametric.tbl"))
    if len(tables) != reruns:
        raise ValueError(
            f"merlin --simulate wrote {len(tables)} tables for {reruns} reruns"
        )
    for table in tables:
        curve = read_parametric(table)
        for model, values in maxima.items():
            top = curve.filter(pl.col("model") == model)["lod"].drop_nans().max()
            if isinstance(top, float):
                values.append(top)
    rows = []
    for model, values in maxima.items():
        row = result_row(scenario, rep, chrom, f"merlin_sim_{model}", None, {
            "lod_at_locus": None, "max_lod": None, "max_cm": None})  # fmt: skip
        row.update(
            n_reruns=len(values),
            n_gt15=sum(v > 1.5 for v in values),
            n_gt3=sum(v > 3 for v in values),
        )
        rows.append(row)
    return rows


def work_folder(
    args: argparse.Namespace, scenario: Scenario, rep: int, chrom: str
) -> Path:
    """The scratch folder of one unit, `repNNNN` for a genome-wide fault unit."""
    suffix = "" if chrom == "all" else f"_chr{chrom}"
    return args.out / "work" / scenario.name / f"rep{rep:04d}{suffix}"


def run_linkage_row(
    scenario: Scenario, rep: int, chrom: str, args: argparse.Namespace
) -> list[dict]:
    """One replicate on one chromosome, from simulation to LOD scores."""
    family = sim.FAMILIES[scenario.family]
    data = load_chrom(args.data, chrom)
    replicate = simulate_replicate(scenario, rep, data)
    work = work_folder(args, scenario, rep, chrom)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    ped = work / f"{STEM}.ped"
    ped.write_text(sim.pedigree_text(family, replicate.status))
    vcf = work / f"{STEM}.vcf"
    write_vcf(vcf, family, [(data, replicate)])
    run_linkdatagen(
        ped, vcf, args.data / "annot" / f"chr{chrom}.tsv.gz", args.pop,
        work / "run", regions=chrom, checks=False,
    )  # fmt: skip
    folder = run_merlin_script(
        work / "run" / "merlin", chrom, work / "merlin", model_table(scenario)
    )
    locus_cm = (
        None if replicate.locus is None else float(data.maps.average[replicate.locus])
    )
    rows = analysis_rows(scenario, rep, chrom, folder, locus_cm)
    if scenario.kind == "alt" and family.simulate:
        rows += merlin_simulation_rows(scenario, rep, chrom, folder, args.reruns)
    return rows


# --- faults -------------------------------------------------------------------------

CONDITIONS = ("none", "swap", "sex")


def flagged_pairs(run: dict) -> set[frozenset[str]]:
    """The relatedness pairs a run flagged."""
    return {frozenset((f["iid1"], f["iid2"])) for f in run["relatedness"]["flagged"]}


def check_outcome(
    condition: str, family: sim.Family, run: dict, control: dict | None = None
) -> dict:
    """What `linkdatagen run` flagged, and whether that catches the planted fault.

    `run_flag` is true when the fault is caught (swap: a flagged relatedness pair
    holds a swapped member and was not already flagged in the fault-free `control`
    run; sex: the member's sex check fails) and, for `none`, when anything is
    flagged, which is a false alarm.
    """
    pairs = flagged_pairs(run)
    sex_flags = [s["iid"] for s in run["sex"] if s["flag"] is not None]
    if condition == "swap":
        assert family.swap is not None
        new = pairs - (flagged_pairs(control) if control else set())
        caught = any(p & set(family.swap) for p in new)
    elif condition == "sex":
        before = (
            [s["iid"] for s in control["sex"] if s["flag"] is not None]
            if control
            else []
        )
        caught = family.sex_error in sex_flags and family.sex_error not in before
    else:
        caught = bool(pairs or sex_flags)
    return {
        "run_flag": caught,
        "relatedness_pairs": len(pairs),
        "sex_flags": len(sex_flags),
    }


MENDEL_MIN_ERRORS = 20
MENDEL_FOLD = 5
"""A faulted member is caught by Mendel counts at this many errors and this many
times the same member's count in the fault-free run of the replicate."""


def read_mendel_counts(run_dir: Path) -> dict[str, int]:
    """Mendel errors per individual, from `MendelErrorsPerSample.txt`."""
    table = pl.read_csv(
        run_dir / "MendelErrorsPerSample.txt", separator="\t", infer_schema=False
    )
    # `na` marks an individual no Mendel check could cover, such as a founder.
    return {
        iid: int(n) if n.isdigit() else 0
        for iid, n in zip(table["IID"], table["ME_Freq"])
    }


def mendel_outcome(
    condition: str,
    family: sim.Family,
    counts: dict[str, int],
    control: dict[str, int],
) -> dict:
    """Whether the run's own Mendel counts expose the faulted members.

    The targets are the swapped pair or the member with the wrong sex. The fault is
    caught when a target has at least `MENDEL_MIN_ERRORS` errors and at least
    `MENDEL_FOLD` times its count in the fault-free run. The raw counts (the highest
    target, and the same member in the control) are returned for the report.
    """
    targets = {
        "swap": list(family.swap or ()),
        "sex": [family.sex_error] if family.sex_error else [],
    }.get(condition, [])
    if not targets:
        return {"mendel_flag": False, "mendel_target": 0, "mendel_control": 0}
    worst = max(targets, key=lambda i: counts.get(i, 0))
    n, base = counts.get(worst, 0), control.get(worst, 0)
    return {
        "mendel_flag": n >= MENDEL_MIN_ERRORS and n >= MENDEL_FOLD * max(base, 1),
        "mendel_target": n,
        "mendel_control": base,
    }


def merlin_error_count(
    merlin_dir: Path, work: Path, chroms: Sequence[str] = AUTOSOMES_AND_X
) -> int:
    """Unlikely genotypes MERLIN's `--error` flags, summed over the chromosomes."""
    work.mkdir(parents=True, exist_ok=True)
    total = 0
    for chrom in chroms:
        stem = f"merlin_{chrom_number(chrom)}_{STEM}"
        prefix = work / stem
        cmd = [merlin_program(chrom), "--error", "--prefix", str(prefix)]
        for flag, ext in (("-d", "dat"), ("-p", "ped"), ("-f", "freq"), ("-m", "map")):
            cmd += [flag, str(merlin_dir / f"{stem}.{ext}")]
        with open(f"{prefix}.out", "w") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        err = Path(f"{prefix}.err")
        if err.exists():
            total += max(len(err.read_text().splitlines()) - 1, 0)
    return total


def run_fault_row(scenario: Scenario, rep: int, args: argparse.Namespace) -> list[dict]:
    """One null family run genome-wide on thinned sites, without and with each fault."""
    family = sim.FAMILIES[scenario.family]
    chroms = getattr(args, "chroms", AUTOSOMES_AND_X)
    blocks = []
    for chrom in chroms:
        data = load_chrom(args.data, chrom).thinned(args.thin)
        blocks.append((data, simulate_replicate(scenario, rep, data)))
    work = work_folder(args, scenario, rep, "all")
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    annotation = work / "annot.tsv.gz"
    thin_annotation(args.data, [d for d, _ in blocks], annotation)
    status = blocks[0][1].status
    control: dict | None = None
    control_counts: dict[str, int] = {}
    rows = []
    for condition in CONDITIONS:
        folder = work / condition
        folder.mkdir()
        ped = folder / f"{STEM}.ped"
        ped.write_text(sim.pedigree_text(family, status, sex_error=condition == "sex"))
        vcf = folder / f"{STEM}.vcf"
        write_vcf(vcf, family, blocks, swap=condition == "swap")
        run = run_linkdatagen(
            ped, vcf, annotation, args.pop, folder / "run", regions=None, checks=True
        )
        vcf.unlink()
        counts = read_mendel_counts(folder / "run")
        if condition == "none":
            control, control_counts = run, counts
        outcome = check_outcome(condition, family, run, control)
        outcome |= mendel_outcome(condition, family, counts, control_counts)
        errors = merlin_error_count(
            folder / "run" / "merlin", folder / "error_check", chroms
        )
        rows.append(
            {"scenario": scenario.name, "rep": rep, "condition": condition,
             **outcome, "merlin_errors": errors}
        )  # fmt: skip
    return rows


def thin_annotation(data: Path, chroms: list[ChromData], out: Path) -> None:
    """A genome-wide annotation holding only the (thinned) simulated sites."""
    header: list[str] = []
    lines: list[str] = []
    for d in chroms:
        head, rows = read_annotation_rows(
            data / "annot" / f"chr{d.chrom}.tsv.gz", d.chrom
        )
        header = head
        keep = {int(p) for p in d.pos}
        lines += [r for r in rows if int(r.split("\t", 2)[1]) in keep]
    with gzip.open(out, "wt") as handle:
        handle.writelines(header)
        handle.writelines(lines)


# --- run rows -----------------------------------------------------------------------


def write_rows(path: Path, rows: list[dict]) -> None:
    """Write the rows to a temporary name, then rename, so a killed task leaves no
    file that counts as finished."""
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(f".{path.name}.part")
    pl.DataFrame(rows, infer_schema_length=None).write_csv(partial, separator="\t")
    os.replace(partial, path)


def run_rows(args: argparse.Namespace) -> int:
    """Do `--count` plan rows from `--first`; returns the number that failed."""
    plan = pl.read_csv(args.plan, separator="\t", schema_overrides={"chrom": pl.String})
    failed = 0
    for row in plan.slice(args.first, args.count).iter_rows(named=True):
        scenario, rep, chrom = BY_NAME[row["scenario"]], row["rep"], row["chrom"]
        kind = "fault" if scenario.kind == "fault" else "linkage"
        target = (
            args.out / "results" / scenario.name / f"rep{rep:04d}_chr{chrom}.{kind}.tsv"
        )
        if target.exists():
            continue
        try:
            rows = (
                run_fault_row(scenario, rep, args)
                if scenario.kind == "fault"
                else run_linkage_row(scenario, rep, chrom, args)
            )
        except Exception as error:  # noqa: BLE001  one bad unit must not end the bundle
            print(
                f"FAILED {scenario.name} rep {rep} chr {chrom}: "
                f"{type(error).__name__}: {error}",
                file=sys.stderr,
            )
            failed += 1
            continue
        finally:
            if not args.keep_work:
                shutil.rmtree(
                    work_folder(args, scenario, rep, chrom), ignore_errors=True
                )
        write_rows(target, rows)
    return failed


# --- command line -------------------------------------------------------------------


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    summary = (__doc__ or "").strip().split("\n")[0]
    parser = argparse.ArgumentParser(description=summary)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("prepare", help="founder haplotypes for one chromosome")
    p.add_argument("--chrom", required=True, help="1 to 22 or X")
    p.add_argument(
        "--panel-template", required=True,
        help="panel path with {chrom} for the chromosome, e.g. chr1 files use chr{chrom}",
    )  # fmt: skip
    p.add_argument("--panel-x", type=Path, help="the chromosome X panel file")
    p.add_argument("--samples", type=Path, required=True)
    p.add_argument("--population", default="CEU")
    p.add_argument("--max-samples", type=int, default=100)
    p.add_argument("--annotation", type=Path, required=True)
    p.add_argument("--map-mat", type=Path, help="deCODE maternal map, Eagle format")
    p.add_argument("--map-pat", type=Path, help="deCODE paternal map, Eagle format")
    p.add_argument("--out", type=Path, required=True)

    p = sub.add_parser("plan", help="list the units of work")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--alt-reps", type=int)
    p.add_argument("--null-reps", type=int)
    p.add_argument("--fault-reps", type=int)
    p.add_argument(
        "--reps", action="append", default=[], metavar="SCENARIO=N",
        help="replicates of one scenario; overrides the counts above",
    )  # fmt: skip

    p = sub.add_parser("run", help="run plan rows")
    p.add_argument("--data", type=Path, required=True, help="the prepare output")
    p.add_argument("--plan", type=Path, required=True)
    p.add_argument("--first", type=int, default=0)
    p.add_argument("--count", type=int, default=1)
    p.add_argument("--pop", default="EUR", help="annotation population for frequencies")
    p.add_argument("--reruns", type=int, default=25, help="merlin --simulate reruns")
    p.add_argument("--thin", type=int, default=THIN)
    p.add_argument("--keep-work", action="store_true")
    p.add_argument("--out", type=Path, required=True)

    p = sub.add_parser("report", help="aggregate the results")
    p.add_argument("--results", type=Path, required=True)
    p.add_argument("--plan", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    if args.command == "prepare":
        prepare(args)
    elif args.command == "plan":
        counts = {
            f"{kind}": getattr(args, f"{kind}_reps")
            for kind in ("alt", "null", "fault")
        }
        reps = {s.name: counts[s.kind] for s in SCENARIOS if counts[s.kind] is not None}
        reps |= {k: int(v) for k, v in (r.split("=") for r in args.reps)}
        unknown = set(reps) - set(BY_NAME)
        if unknown:
            raise SystemExit(f"unknown scenarios in --reps: {sorted(unknown)}")
        plan = build_plan(reps=reps)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        plan.write_csv(args.out, separator="\t")
        print(f"{plan.height} rows", file=sys.stderr)
    elif args.command == "run":
        return 1 if run_rows(args) else 0
    else:
        return gene_drop_report.report(args.results, args.plan, args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
