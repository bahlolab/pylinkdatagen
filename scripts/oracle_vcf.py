# /// script
# requires-python = ">=3.12"
# dependencies = ["pylinkdatagen", "numpy>=2", "polars>=1"]
#
# [tool.uv.sources]
# pylinkdatagen = { path = "..", editable = true }
# ///
"""Compare `linkdatagen run` with the Perl r997 on VCF input and a version-2 annotation.

r997 cannot read version-2 annotations, and its vcf2linkdatagen.pl handles VCFs
differently from the port's reader, so the port's called genotypes are handed to
`linkdatagen.pl -data m` instead, and both programs start from the same markers:

  uv run scripts/oracle_vcf.py inputs --ped P --vcf V --annot A --regions 22,X --out IN
  linkdatagen.pl -data m -pedfile P -whichSamplesFile P.ws -callFile IN/calls.brlmm \\
      -chip 1 -annotDir IN -pop CEU ... -outputDir out
  linkdatagen run --ped P --vcf V --annot A --pop CEU --regions 22,X --sex-check off ... --out PORT
  uv run scripts/oracle_vcf.py compare --perl PERL_DIR --port PORT --names IN/names.tsv

Run the port with `--sex-check off`: r997 sees the X calls of individuals of unknown sex,
which the default `warn` masks (divergence 37).

`inputs` writes a universal-format annotation (`annotHapMap2U.txt`), a BRLMM call file,
the pedigree and its which-samples file, and `names.tsv`, which maps the synthetic rs
names r997 is given back to the annotation IDs. Alleles A and B are swapped for r997, so
that it reads the version-2 allele-B frequencies as written: r997 reads allele-A
frequencies, and computing them as 1 - B changes the last bit of heterozygosity, which
flips ties in marker selection. Calls are recoded to match (2 minus the B count).

`compare` diffs r997's out_tables, out_merlin and out_plink against the port's output
after undoing the name mapping and the allele swap. It reports each file as `same`,
`same after normalising` (and what was normalised), `known divergence` (with the
differing lines; see docs/divergences.md) or `DIFF`, and exits 1 on any DIFF. Tables
r997 writes for every chromosome are compared on the chromosomes the port wrote. Use
r997-tiebreak: plain r997 breaks selection ties in hash order.

`scripts/annotation/compare_r997_trio.sbatch` runs the whole comparison on a Slurm cluster.
"""

import argparse
import difflib
import re
import shutil
import sys
from collections.abc import Callable, Iterable
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.cli import parse_callable
from pylinkdatagen.io.annotation import parse_regions
from pylinkdatagen.io.annotation_v2 import read_annotation_v2
from pylinkdatagen.io.genotypes.vcf import peek_vcfs, read_vcf
from pylinkdatagen.io.pedigree import read_sample_names
from pylinkdatagen.model import MISSING, TEXT_SUFFIX, Genotypes, Markers
from pylinkdatagen.run.pipeline import (
    PedigreeInput,
    RunConfig,
    check_population,
    drop_pseudoautosomal,
    filter_chromosomes,
    keep_called,
    match_pedigree,
    read_inputs,
)
from pylinkdatagen.writers.merlin import (
    dat_halves,
    is_genome_script,
    left_out_halves,
    r997_readme,
    script_difference,
    script_stem,
)

ANNOTATION_HEADER = (
    "# LINKDATAGEN annotation file for MPS and Illumina SNP chip data (rs numbers only)\n"
    "# Converted from a version-2 annotation by scripts/oracle_vcf.py; alleles A and B swapped\n"
    "# Minimum LINKDATAGEN revision: 788\n"
)
# Files where a documented divergence is expected; their differences are printed, not failed.
KNOWN_DIVERGENCES = {
    "missingMarkers.txt": "divergence 4: r997 bins each chromosome's last SNP on its own",
}
OTHER_HAPMAP2 = ("ASW", "CHB", "CHD", "GIH", "JPT", "LWK", "MEX", "MKK", "TSI", "YRI")
CHROM_CODE = {"X": 23}

# --- inputs -------------------------------------------------------------------------


def called_markers(config: RunConfig) -> tuple[Markers, Genotypes, PedigreeInput]:
    """The port's called markers and genotypes, as `linkdatagen run` has them before QC."""
    with ExitStack() as stack:
        file_samples, vcfs = peek_vcfs(config.vcfs, stack)
        raw = read_inputs(config, file_samples)
        check_population(raw.header, config.pop)
        inputs = match_pedigree(raw.pedigree, raw.vcf_samples, config.sample_names)
        usable = filter_chromosomes(raw.markers, config.pop, config.regions)
        markers, _ = drop_pseudoautosomal(usable, raw.header.meta.get("build", ""))
        genotypes, _ = read_vcf(
            config.vcfs,
            markers,
            inputs.vcf_names,
            inputs.sample_ids,
            config.filters,
            config.absent_fill(inputs.vcf_names),
            handles=vcfs,
        )
    called, calls = keep_called(markers, genotypes)
    return called, calls, inputs


def rs_names(frame: pl.DataFrame) -> pl.Series:
    """Unique rs-style names r997 accepts: rs<chromosome code><9-digit position>."""
    code = frame["chrom"].replace(CHROM_CODE).cast(pl.Int64)
    names = "rs" + (code * 1_000_000_000 + frame["pos"].cast(pl.Int64)).cast(pl.Utf8)
    if names.n_unique() != frame.height:
        raise SystemExit(
            "synthetic rs names collide; one marker per position is needed"
        )
    return names


def frequency_column(perl_pop: str) -> str:
    """r997's name for a HapMap2 population's frequency column."""
    return "allele_frequencies_CEU" if perl_pop == "CEU" else perl_pop


def universal_annotation(
    frame: pl.DataFrame, names: pl.Series, pop: str, perl_pop: str
) -> pl.DataFrame:
    """r997's universal annotation with A and B swapped, so A's frequency is the port's B.

    The port's `pop` frequencies go in r997's `perl_pop` column and the other
    population columns are NA; r997 finds a population by its column's position, so
    the columns keep r997's order. Positions, cM and frequencies are written as the
    port read them (`TEXT_SUFFIX`).
    """
    if perl_pop not in ("CEU", *OTHER_HAPMAP2):
        raise SystemExit(f"--perl-pop must be a HapMap2 population, not {perl_pop}")
    populations: dict[str, str | pl.Series] = {
        frequency_column(p): "NA" for p in ("CEU", *OTHER_HAPMAP2)
    }
    populations[frequency_column(perl_pop)] = frame[f"{pop}{TEXT_SUFFIX}"]
    return pl.DataFrame(
        {
            "Chrom": "chr" + frame["chrom"],
            "physical_position_build37": frame[f"pos{TEXT_SUFFIX}"],
            "rs_name": names,
            "Strand": "+",
            "TOPBOT": "T",
            "deCODE_genetic_map_position": frame[f"cm{TEXT_SUFFIX}"],
            "A": frame["allele_b"],
            "B": frame["allele_a"],
            **populations,
        }
    )


READER_HEADER = (
    "# LINKDATAGEN annotation file for MPS and Illumina SNP chip data (rs numbers only)\n"
    "# Converted from a version-2 annotation by scripts/oracle_vcf.py; alleles A and B in\n"
    "# alphabetical order, as in the original annotations\n"
    "# Minimum LINKDATAGEN revision: 788\n"
)


def reader_annotation(
    swapped: pl.DataFrame, perl_pop: str
) -> tuple[pl.DataFrame, pl.Series]:
    """The annotation `vcf2linkdatagen.pl` reads, and which markers differ from `swapped`.

    The Perl codes a heterozygote by looking up the alphabetically sorted pair as A then
    B, so it needs A before B, as every original annotation has. Where the swapped file
    has A after B, the two alleles are exchanged and the frequency becomes that of the
    new A allele, one minus the written value. The second result is True at those markers.
    """
    column = frequency_column(perl_pop)
    flipped = swapped["A"] > swapped["B"]
    frequency = pl.col(column).cast(pl.Float64, strict=False)
    reader = swapped.with_columns(
        pl.when(flipped).then(pl.col("B")).otherwise(pl.col("A")).alias("A"),
        pl.when(flipped).then(pl.col("A")).otherwise(pl.col("B")).alias("B"),
        pl.when(flipped)
        .then((1 - frequency).round(10).cast(pl.String))
        .otherwise(pl.col(column))
        .alias(column),
    )
    return reader, flipped


def recode_flipped(lines: list[str], flipped: set[str]) -> list[str]:
    """BRLMM lines with the codes 0 and 2 exchanged at the flipped markers.

    A line is a marker name and one code per sample, tab separated, with no header.
    Codes 1 and -1 stay. A line of a marker that is not flipped is returned as it was.
    """
    swap = {"0": "2", "2": "0"}
    recoded = []
    for line in lines:
        name, *codes = line.rstrip("\n").split("\t")
        if name in flipped:
            codes = [swap.get(code, code) for code in codes]
        recoded.append("\t".join([name, *codes]))
    return recoded


def recode_brlmm(args: argparse.Namespace) -> None:
    """Write the call file `linkdatagen.pl` reads, in the swapped orientation."""
    flipped = set(args.flipped.read_text().split())
    lines = args.brlmm.read_text().splitlines()
    args.out.write_text("".join(f"{line}\n" for line in recode_flipped(lines, flipped)))
    print(f"{len(lines)} markers read, {len(flipped)} flipped markers in the list")


def swapped_calls(names: pl.Series, calls: np.ndarray) -> pl.DataFrame:
    """BRLMM rows: name then, per sample, the count of the swapped B allele."""
    swapped = np.where(calls == MISSING, MISSING, 2 - calls).astype(np.int64)
    columns = [pl.Series(f"s{i}", swapped[:, i]) for i in range(swapped.shape[1])]
    return pl.DataFrame({"name": names}).with_columns(columns)


def usable_sites(args: argparse.Namespace) -> pl.DataFrame:
    """The annotation's sites on the run's chromosomes, without pseudoautosomal ones."""
    markers, header = read_annotation_v2(args.annot, text_populations=(args.pop,))
    regions = parse_regions(args.regions) if args.regions else None
    usable = filter_chromosomes(markers, args.pop, regions)
    kept, _ = drop_pseudoautosomal(usable, header.meta.get("build", ""))
    return kept.frame


def write_r997_annotations(
    out: Path, frame: pl.DataFrame, names: pl.Series, pop: str, perl_pop: str
) -> pl.Series:
    """Write r997's annotation and the reader's copy; return which markers were flipped."""
    swapped = universal_annotation(frame, names, pop, perl_pop)
    reader, flipped = reader_annotation(swapped, perl_pop)
    for path, table, header_text in (
        (out / "annotHapMap2U.txt", swapped, ANNOTATION_HEADER),
        (out / "reader" / "annotHapMap2U.txt", reader, READER_HEADER),
    ):
        with path.open("w") as handle:
            handle.write(header_text)
            table.write_csv(handle, separator="\t", null_value="NA")
    return flipped


def write_targets(path: Path, frame: pl.DataFrame) -> None:
    """Write the (chromosome, position) of each site in r997's chromosome order."""
    ordered = frame.with_columns(
        pl.col("chrom").replace(CHROM_CODE).cast(pl.Int64).alias("code")
    ).sort("code", "pos")
    ordered.select("chrom", "pos").write_csv(path, separator="\t", include_header=False)


def write_annotation(args: argparse.Namespace) -> None:
    """Write r997's annotation and the call targets from a version-2 annotation alone.

    This is the first half of `write_inputs`, for runs where r997 calls the genotypes
    itself (`vcf2linkdatagen.pl`) and no port run exists yet. It writes the same
    `annotHapMap2U.txt` and `names.tsv`, and `targets.tsv` (chromosome, position) for
    calling.
    """
    frame = usable_sites(args)
    out: Path = args.out
    (out / "reader").mkdir(parents=True, exist_ok=True)
    names = rs_names(frame)
    flipped = write_r997_annotations(out, frame, names, args.pop, args.perl_pop)
    pl.DataFrame({"rs_name": names, "id": frame["id"]}).write_csv(
        out / "names.tsv", separator="\t"
    )
    (out / "flipped.txt").write_text("".join(f"{n}\n" for n in names.filter(flipped)))
    write_targets(out / "targets.tsv", frame)
    print(f"{frame.height} markers written to {out}")


def write_inputs(args: argparse.Namespace) -> None:
    """Write r997 `-data m` inputs from the port's called markers."""
    config = RunConfig(
        ped=args.ped,
        vcfs=tuple(args.vcf),
        annotation=args.annot,
        pop=args.pop,
        absent_as_ref=args.absent_as_ref,
        absent_window=args.absent_window,
        callable_beds=parse_callable(args.callable),
        sample_names=read_sample_names(args.sample_names),
        regions=parse_regions(args.regions) if args.regions else None,
    )
    called, calls, inputs = called_markers(config)
    frame = called.frame
    names = rs_names(frame)
    out: Path = args.out
    out.mkdir(parents=True, exist_ok=True)

    with (out / "annotHapMap2U.txt").open("w") as handle:
        handle.write(ANNOTATION_HEADER)
        universal_annotation(frame, names, args.pop, args.perl_pop).write_csv(
            handle, separator="\t", null_value="NA"
        )
    swapped_calls(names, calls.calls).write_csv(
        out / "calls.brlmm", separator="\t", include_header=False
    )
    pl.DataFrame({"rs_name": names, "id": frame["id"]}).write_csv(
        out / "names.tsv", separator="\t"
    )
    shutil.copy(args.ped, out / args.ped.name)
    columns = " ".join(str(c) for c in inputs.samples.columns)
    (out / f"{args.ped.stem}.ws").write_text(columns + "\n")
    print(f"{frame.height} called markers, samples {', '.join(inputs.vcf_names)}")


# --- compare ------------------------------------------------------------------------

Lines = list[str]
Normaliser = Callable[[Lines, Lines], tuple[Lines, Lines, str]]


def read_names(path: Path) -> dict[str, str]:
    """Synthetic rs name to annotation ID."""
    frame = pl.read_csv(path, separator="\t")
    return dict(zip(frame["rs_name"], frame["id"], strict=True))


def fields(path: Path, names: dict[str, str]) -> Lines:
    """Lines with whitespace-separated fields, synthetic names mapped to IDs."""
    with path.open() as handle:
        return [" ".join(names.get(f, f) for f in line.split()) for line in handle]


def unchanged(perl: Lines, port: Lines) -> tuple[Lines, Lines, str]:
    return perl, port, ""


def as_sets(perl: Lines, port: Lines) -> tuple[Lines, Lines, str]:
    return sorted(perl), sorted(port), "order ignored"


def chromosome_rows(chromosomes: set[str]) -> Normaliser:
    """Keep the header and rows of the port's chromosomes in per-chromosome tables."""

    def keep(lines: Lines) -> Lines:
        return [
            ln for ln in lines if not ln[:1].isdigit() or ln.split()[0] in chromosomes
        ]

    def normalise(perl: Lines, port: Lines) -> tuple[Lines, Lines, str]:
        return keep(perl), keep(port), "rows for other chromosomes dropped"

    return normalise


def missing_sections(chromosomes: set[str]) -> Normaliser:
    """Keep the port's chromosomes' lines of missingMarkers.txt.

    Bin lines start `chr<code> bin`, and each chromosome's summary starts
    `# of Snps chosen from chromosome <code> is`; lines after either belong to it.
    """
    pattern = re.compile(r"^chr(\w+) bin|chromosome (\w+) is")

    def keep(lines: Lines) -> Lines:
        kept: Lines = []
        current = None
        for line in lines:
            if found := pattern.search(line):
                current = found[1] or found[2]
            if current is None or current in chromosomes:
                kept.append(line)
        return kept

    def normalise(perl: Lines, port: Lines) -> tuple[Lines, Lines, str]:
        return keep(perl), keep(port), "sections for other chromosomes dropped"

    return normalise


def ordered_columns(perl: Lines, port: Lines) -> tuple[Lines, Lines, str]:
    """Chromosome, SNP, cM, heterozygosity and position; allele and frequency differ by the swap."""

    def pick(line: str) -> str:
        parts = line.split()
        if len(parts) < 9:  # separator and count lines between chromosomes
            return line
        return " ".join(parts[i] for i in (0, 1, 4, 6, 8))

    return (
        [pick(ln) for ln in perl[1:]],
        [pick(ln) for ln in port[1:]],
        "allele, frequency and rs columns ignored (allele swap)",
    )


def flip(allele: str) -> str:
    return {"1": "2", "2": "1"}.get(allele, allele)


def unordered(a: str, b: str, swap: bool) -> str:
    """One genotype as a sorted pair, alleles 1 and 2 swapped if asked."""
    if swap:
        a, b = flip(a), flip(b)
    return "/".join(sorted((a, b)))


def merlin_line(line: str, swap: bool) -> str:
    """A MERLIN pedigree line with `a/b` genotypes as unordered pairs."""
    parts = line.split()
    return " ".join(
        unordered(*p.split("/"), swap=swap) if "/" in p else p for p in parts
    )


def plink_line(line: str, swap: bool) -> str:
    """A PLINK pedigree line (six leading columns, then allele pairs) as unordered pairs."""
    parts = line.split()
    head, alleles = parts[:6], parts[6:]
    pairs = [
        unordered(a, b, swap) for a, b in zip(alleles[::2], alleles[1::2], strict=True)
    ]
    return " ".join(head + pairs)


def pedigree_genotypes(line_form: Callable[[str, bool], str]) -> Normaliser:
    def normalise(perl: Lines, port: Lines) -> tuple[Lines, Lines, str]:
        return (
            [line_form(ln, True) for ln in perl],
            [line_form(ln, False) for ln in port],
            "alleles 1 and 2 swapped back",
        )

    return normalise


def merlin_freq(perl: Lines, port: Lines) -> tuple[Lines, Lines, str]:
    def swap(line: str) -> str:
        parts = line.split()
        return " ".join([parts[0], parts[2], parts[1]]) if parts[0] == "F" else line

    return [swap(ln) for ln in perl], port, "allele frequencies swapped back"


def normaliser(name: str, chromosomes: set[str]) -> Normaliser:
    """How to compare one output file."""
    if name in {
        "MendelErrorsPerChromosome.txt",
        "SNP_TotalCountPerChromosome.txt",
        "SNP_SelectedCountPerChromosome.txt",
    }:
        return chromosome_rows(chromosomes)
    if name == "missingMarkers.txt":
        return missing_sections(chromosomes)
    # r997 writes both tables in hash order (see tests/test_qc_oracle.py).
    if name in {"selectedSNPs.txt", "familySpecificMendelianErrorGenotypesWiped.txt"}:
        return as_sets
    if name == "orderedSNPs.txt":
        return ordered_columns
    if name.endswith(".freq"):
        return merlin_freq
    if name == "plink.ped":
        return pedigree_genotypes(plink_line)
    if name.startswith("merlin_") and name.endswith(".ped"):
        return pedigree_genotypes(merlin_line)
    return unchanged


# Divergence 4 (r997 bins each chromosome's last SNP on its own) can change the last
# marker chosen on a chromosome. When that is the only difference in selection, those
# markers are left out of the MERLIN and PLINK comparisons, row by row and column by
# column, so everything else in those files is still checked.


def chromosome_of(marker: str) -> str:
    return marker.split(":")[0]


def position_of(marker: str) -> int:
    return int(marker.split(":")[1])


def last_selected(markers: Iterable[str]) -> set[str]:
    """The last selected marker on each chromosome."""
    last: dict[str, str] = {}
    for m in markers:
        c = chromosome_of(m)
        if c not in last or position_of(m) > position_of(last[c]):
            last[c] = m
    return set(last.values())


def divergence4_markers(perl: Lines, port: Lines) -> set[str] | None:
    """Markers selected by only one side, if all are a chromosome's last selected marker."""
    perl_set, port_set = set(perl), set(port)
    differing = perl_set ^ port_set
    if differing <= last_selected(perl_set) | last_selected(port_set):
        return differing
    return None


def layout(path: Path, names: dict[str, str]) -> Lines:
    """Marker (or trait) per genotype column: `.dat` entries or `plink.map` rows."""
    rows = fields(path, names)
    if path.name == "plink.map":
        return [r.split()[1] for r in rows]
    return [r.split()[1] for r in rows if r.split()[0] != "E"]


def layout_file(ped: Path) -> Path:
    """The file giving the column layout of a pedigree file."""
    if ped.name == "plink.ped":
        return ped.with_name("plink.map")
    if ped.name == "merlin_genome_fam.ped":
        return ped.with_name("merlin_autosome_fam.dat")
    return ped.with_suffix(".dat")


def without_columns(lines: Lines, keep: list[bool], head: int, width: int) -> Lines:
    """Pedigree lines without the genotype columns not in `keep`."""
    out = []
    for line in lines:
        parts = line.split()
        cols = [
            parts[head + i * width : head + (i + 1) * width] for i in range(len(keep))
        ]
        out.append(
            " ".join(
                parts[:head]
                + [t for c, k in zip(cols, keep, strict=True) if k for t in c]
            )
        )
    return out


def without_markers(
    lines: Lines, path: Path, names: dict[str, str], excluded: set[str]
) -> Lines:
    """`lines` of the file at `path` without the `excluded` markers' rows or columns."""
    if not excluded:
        return lines
    name = path.name
    if name.endswith(".ped"):
        keep = [m not in excluded for m in layout(layout_file(path), names)]
        plink = name == "plink.ped"
        return without_columns(
            lines, keep, head=6 if plink else 5, width=2 if plink else 1
        )
    if name.endswith(".freq"):
        out, skip = [], False
        for line in lines:
            if line.startswith("M "):
                skip = line.split()[1] in excluded
            if not skip:
                out.append(line)
        return out
    if name.endswith((".map", ".dat")) or name == "selectedSNPs.txt":
        return [ln for ln in lines if not excluded & set(ln.split())]
    return lines


PORT_DIRS = {"out_tables": ".", "out_merlin": "merlin", "out_plink": "plink"}


def port_file(perl_file: Path, perl: Path, port: Path) -> Path:
    """Where the port writes the file r997 wrote at `perl_file` (under `perl`)."""
    top, *rest = perl_file.relative_to(perl).parts
    return port.joinpath(PORT_DIRS[top], *rest)


def port_chromosomes(port: Path) -> set[str]:
    """Chromosome codes the port wrote, from its per-chromosome total table."""
    with (port / "SNP_TotalCountPerChromosome.txt").open() as handle:
        return {ln.split()[0] for ln in handle if ln[:1].isdigit()}


def perl_files(perl: Path) -> Iterable[Path]:
    """r997's output files, including those in subdirectories such as out_merlin/genome."""
    for sub in PORT_DIRS:
        yield from sorted(p for p in (perl / sub).rglob("*") if p.is_file())


def differing_lines(perl: Lines, port: Lines) -> Lines:
    """The lines of a unified diff that differ, r997 marked `<` and the port `>`."""
    diff = difflib.unified_diff(perl, port, lineterm="", n=0)
    return [
        ("< " if ln[0] == "-" else "> ") + ln[1:]
        for ln in diff
        if ln[:1] in "+-" and not ln.startswith(("+++", "---"))
    ]


def compare_script(
    perl_file: Path,
    other: Path,
    label: str,
    halves: tuple[str, ...] | None = None,
    stem: str = "",
) -> str:
    """Divergence 61: the `.in` scripts differ in how the check step keeps its files.

    The check and `mv` lines must be r997's once the folder change is undone, and
    the analysis lines must be r997's as they are. `halves` is None for a chromosome
    script, and for a genome script the halves whose data file holds a marker.
    """
    theirs = perl_file.read_text(errors="replace")
    ours = other.read_text(errors="replace")
    if theirs == ours:
        return f"same: {label}"
    if difference := script_difference(theirs, ours, halves, stem):
        return f"DIFF: {label} ({difference})"
    if left_out := left_out_halves(theirs, ours, stem):
        return (
            f"known divergence: {label} (divergences 61 and 63: check step in its own "
            f"folder, and no marker for {', '.join(left_out)}; other lines same)"
        )
    return (
        f"known divergence: {label} (divergence 61: check step in its own folder; "
        "check, mv and analysis lines same)"
    )


def compare_readme(perl_file: Path, other: Path, label: str) -> str | None:
    """Divergence 61: the README differs only in its advice on running the scripts.

    Returns the report line, or None when the README differs in anything else.
    """
    theirs = perl_file.read_text(errors="replace")
    ours = other.read_text(errors="replace")
    if theirs == ours:
        return f"same: {label}"
    if theirs == r997_readme(ours):
        return (
            f"known divergence: {label} (divergence 61: advice on running the scripts)"
        )
    return None


MAP_HEADER = "CHROMOSOME\tMARKER\tPOSITION\n"


def compare_missing_file(perl_file: Path, label: str, other: Path) -> str:
    """A file only r997 wrote: known divergence 64 when it is for a chromosome with no marker.

    `other` is where the port would have written it. The report is the plain `r997 only`
    line when the port wrote no MERLIN folder or r997 wrote no `.map` for the chromosome.
    Otherwise the r997 `.map` of the chromosome must be exactly the header line, or the port
    lost files and the report is a DIFF.
    """
    match = re.fullmatch(r"merlin_(\d+)_(.+)\.(?:ped|dat|map|freq|in)", perl_file.name)
    if match is None or perl_file.parent.name == "genome" or not other.parent.exists():
        return f"r997 only: {label}"
    map_file = perl_file.with_name(f"merlin_{match[1]}_{match[2]}.map")
    if not map_file.exists():
        return f"r997 only: {label}"
    text = map_file.read_text(errors="replace")
    if text == MAP_HEADER:
        return f"known divergence: {label} (divergence 64: no marker on the chromosome)"
    return f"DIFF: {label} (r997 wrote it and the chromosome has markers)"


def compare_file(
    perl_file: Path,
    perl: Path,
    port: Path,
    names: dict[str, str],
    chromosomes: set[str],
    excluded: set[str],
) -> str:
    """The report for `perl_file`: one line, plus the differences for known divergences."""
    label = str(perl_file.relative_to(perl))
    other = port_file(perl_file, perl, port)
    if not other.exists():
        return compare_missing_file(perl_file, label, other)
    if perl_file.suffix == ".in":
        stem = script_stem(other.name)
        genome = is_genome_script(other.name)
        halves = dat_halves(other.parent, stem) if genome else None
        return compare_script(perl_file, other, label, halves, stem)
    if perl_file.name == "README.txt" and (
        note := compare_readme(perl_file, other, label)
    ):
        return note
    perl_lines, port_lines = fields(perl_file, names), fields(other, {})
    if perl_lines == port_lines:
        return f"same: {label}"
    if perl_file.name == "selectedSNPs.txt" and excluded:
        markers = ", ".join(sorted(excluded))
        return f"known divergence: {label} (divergence 4: last marker chosen differently: {markers})"
    a, b, how = normaliser(perl_file.name, chromosomes)(
        without_markers(perl_lines, perl_file, names, excluded),
        without_markers(port_lines, other, {}, excluded),
    )
    if excluded and perl_file.parent.name in {"out_merlin", "out_plink", "genome"}:
        how = ", ".join(filter(None, [how, "divergence-4 markers left out"]))
    if how and a == b:
        return f"same after normalising: {label} ({how})"
    lines = differing_lines(a, b)
    if perl_file.name in KNOWN_DIVERGENCES:
        shown = "\n".join(f"    {ln}" for ln in lines[:10])
        why = KNOWN_DIVERGENCES[perl_file.name]
        return f"known divergence: {label} ({why})\n{shown}"
    return f"DIFF: {label} ({len(lines)} lines)"


def compare(args: argparse.Namespace) -> None:
    """Report how r997's outputs compare with the port's."""
    names = read_names(args.names)
    chromosomes = port_chromosomes(args.port)
    excluded = divergence4_markers(
        fields(args.perl / "out_tables" / "selectedSNPs.txt", names),
        fields(args.port / "selectedSNPs.txt", {}),
    )
    report = [
        compare_file(f, args.perl, args.port, names, chromosomes, excluded or set())
        for f in perl_files(args.perl)
    ]
    print("\n".join(report))
    if any(line.startswith("DIFF") for line in report):
        sys.exit(1)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    inputs = sub.add_parser(
        "inputs", help="Write r997 -data m inputs from the port's calls."
    )
    inputs.add_argument("--ped", type=Path, required=True)
    inputs.add_argument("--vcf", type=Path, nargs="+", action="extend", required=True)
    inputs.add_argument("--annot", type=Path, required=True)
    inputs.add_argument("--pop", default="CEU", help="population in the v2 annotation")
    inputs.add_argument(
        "--perl-pop", default="CEU", help="HapMap2 population name to give r997 (-pop)"
    )
    inputs.add_argument("--regions", default=None, help="e.g. 22,X; default all")
    inputs.add_argument(
        "--absent-as-ref",
        action="store_true",
        help="as linkdatagen run --absent-as-ref",
    )
    inputs.add_argument(
        "--absent-window",
        type=int,
        default=10_000,
        help="as linkdatagen run --absent-window",
    )
    inputs.add_argument(
        "--callable",
        action="append",
        default=[],
        metavar="[SAMPLE=]BED",
        help="as linkdatagen run --callable (repeatable)",
    )
    inputs.add_argument(
        "--sample-names", type=Path, help="as linkdatagen run --sample-names"
    )
    inputs.add_argument("--out", type=Path, required=True)
    annot = sub.add_parser(
        "annot", help="Write r997's annotation and call targets from a v2 annotation."
    )
    annot.add_argument("--annot", type=Path, required=True)
    annot.add_argument("--pop", default="CEU", help="population in the v2 annotation")
    annot.add_argument(
        "--perl-pop", default="CEU", help="HapMap2 population name to give r997 (-pop)"
    )
    annot.add_argument("--regions", default=None, help="e.g. 22,X; default all")
    annot.add_argument("--out", type=Path, required=True)
    recode = sub.add_parser(
        "recode", help="Exchange codes 0 and 2 at flipped markers of a BRLMM file."
    )
    recode.add_argument("--brlmm", type=Path, required=True)
    recode.add_argument("--flipped", type=Path, required=True, help="flipped.txt")
    recode.add_argument("--out", type=Path, required=True)
    cmp = sub.add_parser("compare", help="Compare r997 outputs with the port's.")
    cmp.add_argument("--perl", type=Path, required=True, help="r997 -outputDir parent")
    cmp.add_argument("--port", type=Path, required=True, help="linkdatagen run --out")
    cmp.add_argument("--names", type=Path, required=True, help="names.tsv from inputs")
    args = parser.parse_args()
    if args.command == "inputs":
        write_inputs(args)
    elif args.command == "annot":
        write_annotation(args)
    elif args.command == "recode":
        recode_brlmm(args)
    else:
        compare(args)


if __name__ == "__main__":
    main()
