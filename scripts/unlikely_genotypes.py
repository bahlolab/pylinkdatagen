# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1"]
# ///
"""Explain the MERLIN `--error` unlikely genotypes of the family validation runs.

`scripts/annotation/validate_families.sbatch` runs `merlin --error` on each sub-pedigree
of each case. This script lists the unlikely genotypes, samples some, gathers evidence
for each from the family VCF (and optionally the public raw call set), and gives each a
provisional cause from fixed rules. It needs `bcftools` on PATH for `evidence`.

  uv run scripts/unlikely_genotypes.py list --families F --out O
  uv run scripts/unlikely_genotypes.py sample --out O --n 60 --seed 79
  uv run scripts/unlikely_genotypes.py evidence --families F --out O \\
      [--segdup genomicSuperDups.txt.gz] [--raw-url TEMPLATE]
  uv run scripts/unlikely_genotypes.py classify --out O
  uv run scripts/unlikely_genotypes.py report --out O

Layout read under `--families`: `<case>/merlin_<subped>/merlin_<chr>_<stem>.{check.err,
ped,dat,map}`, `kg/<case>.bcf` for the 1000 Genomes cases and `data/CEPH1463.GRCh38.*.oa.vcf.gz`
for the Platinum Pedigree cases. Chromosome 23 is X. Markers are named
`chrom:pos:ref:alt`. `--raw-url` is a template with `{chrom}`, for the public NYGC raw
joint call set, read by region over HTTPS; it is optional. Members of a sub-pedigree that
have no sample in a VCF are left out of the read and counted in the evidence.

An item is one (case, sub-pedigree, marker). Genotypes are compared as sets of allele
bases, so phase does not matter and a haploid `C` equals `C/C`. Alleles are matched after
trimming the shared suffix and prefix of REF and ALT.

Classification (first rule that fires gives the cause; all rules that fire are listed in
`flags`). The first three are faults of `linkdatagen run` and are kept apart:

  pipeline_allele_coding  records exist at the position but none holds the marker's REF and
                          ALT among its alleles
  pipeline_deletion       an unlikely person carries a deletion or SV allele (END, else
                          SVLEN) that spans the marker position while the genotype was kept
  pipeline_selection      a member carries an ALT allele that is not the marker's, in the
                          marker's own multiallelic record or in another record at the position
  raw_call_missing        (1000 Genomes, with the raw call set) a raw record holds the marker
                          but an unlikely person's raw genotype is missing while the family
                          BCF has one
  panel_differs_from_raw  both genotypes are present and their allele sets differ
  low_depth               the person's DP is below MIN_DP or GQ below MIN_GQ (the raw record
                          first, then the family VCF)
  allele_imbalance        a het call with minor AD fraction below MIN_HET_FRACTION, or a hom
                          or haploid call with other-allele AD fraction of MAX_HOM_OTHER or
                          more
  all_typed_heterozygous  at least MIN_TYPED_HET members are typed in the sub-pedigree and
                          all are heterozygous (the MERLIN ped), a pattern of a collapsed
                          duplication
  nearby_indel            a member carries an indel, deletion or symbolic allele of a record
                          within INDEL_WINDOW bp
  segmental_duplication   the position lies in a segmental duplication interval
  person_cluster          an unlikely person of the item has CLUSTER_MIN or more unlikely
                          markers in a row of adjacent selected markers (a real
                          recombination pattern or a cell-line artefact; the data cannot
                          tell which)
  unexplained             no rule fired
  evidence_failed         the family VCF read failed, or the raw read failed and no rule
                          fired; the error text is in the evidence and the report counts
                          these items. They are never called unexplained.

Two flags are listed in `flags` and never give the cause: `raw_no_matching_record` (the
raw call set has no record that holds the marker, so the comparison is skipped) and
`nearby_indel_uncarried` (an indel allele within the window that no member carries).

`evidence` and `classify` cover every distinct item. `sample` marks the subset to read by
hand: all Platinum Pedigree items and at least `--n` 1000 Genomes items.
MERLIN files are `<case>/merlin_<subped>/merlin_<chr>_<stem>.*`; the stem is the case's
pedigree name and need not equal the folder's sub-pedigree.
"""

import argparse
import functools
import json
import re
import subprocess
import sys
from pathlib import Path

import polars as pl

MIN_DP = 10
MIN_GQ = 20
MIN_HET_FRACTION = 0.25
MAX_HOM_OTHER = 0.15
INDEL_WINDOW = 50
CLUSTER_MIN = 3
NEIGHBOURS = 2
RECORD_WINDOW = 100
MIN_TYPED_HET = 3
RAW_CAUSES = (
    "raw_call_missing",
    "panel_differs_from_raw",
    "low_depth",
    "allele_imbalance",
)
CELL_SEP = "~"
"""Separates the fields of a sample cell in the bcftools format. Not `|`: phased GT has one."""
MERLIN_STEM = r"merlin_(\d+)_(.+)\."
CHECK_ERR = re.compile(MERLIN_STEM + r"check\.err$")
MAP_FILE = re.compile(MERLIN_STEM + r"map$")
KG = "1000 Genomes"
FLAG_ONLY = ("raw_no_matching_record", "nearby_indel_uncarried")
TEXT_COLUMNS = {
    name: pl.String
    for name in (
        "case",
        "subped",
        "stem",
        "family",
        "person",
        "persons",
        "chrom",
        "marker",
        "cluster",
        "cause",
        "flags",
        "family_error",
        "raw_error",
        "raw_status",
    )
}
"""Columns that are always text, so a chromosome `X` or an ID of digits is never a number."""
PIPELINE_FAULTS = ("pipeline_allele_coding", "pipeline_deletion", "pipeline_selection")
PP_VCF = {
    "pp_dv": "CEPH1463.GRCh38.deepvariant.glnexus.oa.vcf.gz",
    "pp_dragen": "CEPH1463.GRCh38.illumina-dragen.oa.vcf.gz",
}
RAW_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
    "working/20201028_3202_raw_GT_with_annot/"
    "20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_{chrom}.recalibrated_variants.vcf.gz"
)
UNLIKELY_SCHEMA = {
    "case": pl.String,
    "subped": pl.String,
    "stem": pl.String,
    "family": pl.String,
    "person": pl.String,
    "chrom": pl.String,
    "pos": pl.Int64,
    "marker": pl.String,
    "ratio": pl.Float64,
}


# --- helpers ------------------------------------------------------------------------


def read_table(path: Path) -> pl.DataFrame:
    """Read a tab-separated table of this script with the text columns kept as text."""
    columns = pl.read_csv(path, separator="\t", n_rows=0).columns
    overrides = {c: t for c, t in TEXT_COLUMNS.items() if c in columns}
    return pl.read_csv(path, separator="\t", schema_overrides=overrides)


def chrom_label(code: str) -> str:
    """The chromosome name used in the file names: `23` is `X`."""
    return "X" if code == "23" else code


def group_of(case: str) -> str:
    """`1000 Genomes` for the `kg_*` cases, `Platinum Pedigree` for the others."""
    return KG if case.startswith("kg_") else "Platinum Pedigree"


def parse_marker(marker: str) -> tuple[str, int, str, str]:
    """Split `chrom:pos:ref:alt`; the allele fields are empty when absent."""
    parts = marker.split(":")
    alleles = parts[2:4] + [""] * (2 - len(parts[2:4]))
    return parts[0], int(parts[1]), alleles[0], alleles[1]


def md_table(frame: pl.DataFrame) -> str:
    """A Markdown table of a data frame."""
    if frame.width == 0:
        return ""
    head = "| " + " | ".join(frame.columns) + " |"
    rule = "|" + "|".join("---" for _ in frame.columns) + "|"
    body = [
        "| " + " | ".join("" if v is None else str(v) for v in row) + " |"
        for row in frame.rows()
    ]
    return "\n".join([head, rule, *body]) + "\n"


# --- list ---------------------------------------------------------------------------


def read_check_err(
    path: Path, case: str, subped: str, stem: str, chrom: str
) -> pl.DataFrame:
    """The rows of one MERLIN `.check.err` file as an unlikely-genotype table.

    `subped` is the folder's sub-pedigree and `stem` the pedigree name in the file name.
    """
    rows = []
    for line in path.read_text().splitlines()[1:]:
        fields = line.split()
        if len(fields) < 4:
            continue
        family, person, marker, ratio = fields[:4]
        rows.append(
            (
                case,
                subped,
                stem,
                family,
                person,
                chrom,
                parse_marker(marker)[1],
                marker,
                float(ratio),
            )
        )
    return pl.DataFrame(rows, schema=UNLIKELY_SCHEMA, orient="row")


def read_all_unlikely(families: Path, cases: list[str]) -> pl.DataFrame:
    """All unlikely genotypes of the given cases, one row per person and marker."""
    frames = [pl.DataFrame(schema=UNLIKELY_SCHEMA)]
    for case in cases:
        for path in sorted((families / case).glob("merlin_*/merlin_*.check.err")):
            found = CHECK_ERR.search(path.name)
            if found:
                chrom, stem = chrom_label(found.group(1)), found.group(2)
                subped = path.parent.name.removeprefix("merlin_")
                frames.append(read_check_err(path, case, subped, stem, chrom))
    return pl.concat(frames)


def read_map(path: Path) -> pl.DataFrame:
    """A MERLIN map as `marker`, `cm` in file (selected marker) order; header skipped."""
    rows = []
    for line in path.read_text().splitlines():
        fields = line.split()
        if len(fields) >= 3 and re.fullmatch(r"-?[\d.]+(e-?\d+)?", fields[2]):
            rows.append((fields[1], float(fields[2])))
    return pl.DataFrame(
        rows, schema={"marker": pl.String, "cm": pl.Float64}, orient="row"
    )


def add_clusters(
    unlikely: pl.DataFrame, orders: dict[tuple[str, str, str], list[str]]
) -> pl.DataFrame:
    """Add `cluster`: an id shared by unlikely markers that are neighbours in the map order.

    `orders` maps (case, subped, chrom) to the selected markers in order. A marker with no
    neighbour in the table gets a cluster of size one.
    """
    out = []
    for (case, subped, chrom), group in unlikely.group_by(
        ["case", "subped", "chrom"], maintain_order=True
    ):
        order = {m: i for i, m in enumerate(orders.get((case, subped, chrom), []))}
        markers = sorted(
            group["marker"].unique().to_list(), key=lambda m: order.get(m, -1)
        )
        ids: dict[str, str] = {}
        previous, current = None, 0
        for marker in markers:
            index = order.get(marker, -10)
            if previous is None or index - previous > 1:
                current += 1
            ids[marker] = f"{case}.{subped}.{chrom}.{current}"
            previous = index
        runs = person_run_sizes(group, order)
        out.append(
            group.with_columns(
                pl.col("marker").replace_strict(ids).alias("cluster"),
                pl.struct("person", "marker")
                .map_elements(
                    lambda s, runs=runs: runs[(s["person"], s["marker"])],
                    return_dtype=pl.Int64,
                )
                .alias("person_run_size"),
            )
        )
    schema = {**UNLIKELY_SCHEMA, "cluster": pl.String, "person_run_size": pl.Int64}
    return pl.concat(out) if out else pl.DataFrame(schema=schema)


def person_run_sizes(
    group: pl.DataFrame, order: dict[str, int]
) -> dict[tuple[str, str], int]:
    """For each (person, marker) the length of the run of adjacent selected markers.

    A run is a stretch of markers that are all unlikely for that person and follow one
    another in the selected marker order. A marker with no place in the order is a run of one.
    """
    sizes: dict[tuple[str, str], int] = {}
    for person, rows in group.group_by("person"):
        name = str(person[0])
        markers = rows["marker"].unique().to_list()
        known = sorted((m for m in markers if m in order), key=lambda m: order[m])
        runs: list[list[str]] = []
        for marker in known:
            if runs and order[marker] - order[runs[-1][-1]] == 1:
                runs[-1].append(marker)
            else:
                runs.append([marker])
        sizes.update({(name, m): len(run) for run in runs for m in run})
        sizes.update({(name, m): 1 for m in markers if m not in order})
    return sizes


def selected_orders(
    families: Path, cases: list[str]
) -> dict[tuple[str, str, str], list[str]]:
    """The selected markers of every map file, keyed by (case, subped, chrom)."""
    orders: dict[tuple[str, str, str], list[str]] = {}
    for case in cases:
        for path in sorted((families / case).glob("merlin_*/merlin_*.map")):
            found = MAP_FILE.search(path.name)
            if found:
                subped = path.parent.name.removeprefix("merlin_")
                key = (case, subped, chrom_label(found.group(1)))
                orders[key] = read_map(path)["marker"].to_list()
    return orders


def count_tables(
    unlikely: pl.DataFrame, orders: dict[tuple[str, str, str], list[str]]
) -> dict[str, pl.DataFrame]:
    """Counts by case, person and chromosome, distinct markers, and clusters."""
    selected = pl.DataFrame(
        [(c, s, ch, len(m)) for (c, s, ch), m in orders.items()],
        schema={
            "case": pl.String,
            "subped": pl.String,
            "chrom": pl.String,
            "selected": pl.Int64,
        },
        orient="row",
    )
    by_case = (
        selected.group_by("case", "subped")
        .agg(pl.col("selected").sum())
        .join(
            unlikely.group_by("case", "subped").agg(
                pl.len().alias("genotypes"),
                pl.col("marker").n_unique().alias("markers"),
            ),
            on=["case", "subped"],
            how="left",
        )
        .with_columns(pl.col("genotypes", "markers").fill_null(0))
        .select("case", "subped", "genotypes", "markers", "selected")
        .with_columns(
            (pl.col("genotypes") / pl.col("selected") * 10_000)
            .round(2)
            .alias("per_10k_selected")
        )
        .sort("case", "subped")
    )
    clusters = (
        unlikely.group_by("cluster")
        .agg(
            pl.col("case").first(),
            pl.col("chrom").first(),
            pl.col("marker").n_unique().alias("markers"),
            pl.col("person").unique().sort().str.join(","),
            pl.col("pos").min().alias("start"),
            pl.col("pos").max().alias("end"),
        )
        .filter(pl.col("markers") > 1)
        .sort("markers", descending=True)
    )
    return {
        "by_case": by_case,
        "by_person": unlikely.group_by("case", "person")
        .len()
        .sort("case", "len", descending=[False, True]),
        "by_chrom": unlikely.group_by("case", "chrom").len().sort("case", "chrom"),
        "clusters": clusters,
    }


def cmd_list(args: argparse.Namespace) -> None:
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    orders = selected_orders(Path(args.families), args.cases)
    unlikely = add_clusters(read_all_unlikely(Path(args.families), args.cases), orders)
    unlikely.write_csv(out / "unlikely.tsv", separator="\t")
    for name, table in count_tables(unlikely, orders).items():
        table.write_csv(out / f"counts_{name}.tsv", separator="\t")
    print(
        f"{unlikely.height} unlikely genotypes, {unlikely['marker'].n_unique()} distinct markers"
    )


# --- sample -------------------------------------------------------------------------


def distinct_items(unlikely: pl.DataFrame) -> pl.DataFrame:
    """One row per distinct (case, sub-pedigree, marker), numbered as `item`.

    The persons of the item are those unlikely in that sub-pedigree, and
    `person_run_max` is the longest run of adjacent unlikely markers of any of them.
    """
    items = (
        unlikely.sort("case", "subped", "chrom", "pos", "person")
        .group_by("case", "subped", "marker", maintain_order=True)
        .agg(
            pl.col("stem").first(),
            pl.col("chrom").first(),
            pl.col("pos").first(),
            pl.col("person").unique(maintain_order=True).str.join(","),
            pl.col("cluster").first(),
            pl.col("person_run_size").max().alias("person_run_max"),
            pl.col("ratio").min(),
        )
        .rename({"person": "persons"})
    )
    return items.sort("case", "chrom", "pos", "subped").with_row_index("item", offset=1)


def mark_items(items: pl.DataFrame, n: int, seed: int) -> pl.DataFrame:
    """Add `marked`: every Platinum Pedigree item and at least `n` 1000 Genomes items.

    The 1000 Genomes items are spread over the kg cases (ceil(n / cases) each, or all a
    case has); a shortfall is filled from the kg items that remain. The draw uses `seed`.
    """
    kg = items.filter(
        pl.col("case").map_elements(group_of, return_dtype=pl.String) == KG
    )
    per_case = -(-n // max(kg["case"].n_unique(), 1))
    picked = [
        g["item"].sample(min(per_case, g.height), seed=seed).to_list()
        for _, g in kg.group_by("case", maintain_order=True)
    ]
    chosen = {i for part in picked for i in part}
    rest = kg.filter(~pl.col("item").is_in(chosen))["item"]
    short = min(n - len(chosen), rest.len())
    if short > 0:
        chosen |= set(rest.sample(short, seed=seed).to_list())
    is_pp = pl.col("case").map_elements(group_of, return_dtype=pl.String) != KG
    return items.with_columns((is_pp | pl.col("item").is_in(chosen)).alias("marked"))


def cmd_sample(args: argparse.Namespace) -> None:
    out = Path(args.out)
    unlikely = read_table(out / "unlikely.tsv")
    items = mark_items(distinct_items(unlikely), args.n, args.seed)
    items.write_csv(out / "sample.tsv", separator="\t")
    print(f"{items.height} items, {items['marked'].sum()} marked for reading by hand")


# --- evidence -----------------------------------------------------------------------


def read_dat_layout(path: Path) -> list[str]:
    """The marker names of a MERLIN `.dat`, with `-` for each single-column field."""
    layout = []
    for line in path.read_text().splitlines():
        fields = line.split()
        if len(fields) >= 2 and fields[0] == "M":
            layout.append(fields[1])
        elif len(fields) >= 2 and fields[0] in {"A", "T", "C", "Z"}:
            layout.append("-")
    return layout


def read_ped_genotypes(ped: Path, dat: Path) -> dict[str, dict[str, str]]:
    """Genotypes by marker then person from a MERLIN `.ped` and `.dat`, as `a/b`.

    Fields after the five pedigree columns follow the `.dat`: one `a/b` token for each
    M line, and one token for each A, T, C or Z line.
    """
    layout = read_dat_layout(dat)
    genotypes: dict[str, dict[str, str]] = {m: {} for m in layout if m != "-"}
    for line in ped.read_text().splitlines():
        fields = line.split()
        if len(fields) < 5:
            continue
        for name, value in zip(layout, fields[5:], strict=False):
            if name != "-":
                genotypes[name][fields[1]] = value
    return genotypes


def neighbour_table(
    markers: list[str], cms: dict[str, float], marker: str
) -> dict[str, object]:
    """The NEIGHBOURS selected markers each side of `marker`, and the gaps to the nearest."""
    index = markers.index(marker)
    left = markers[max(index - NEIGHBOURS, 0) : index]
    right = markers[index + 1 : index + 1 + NEIGHBOURS]
    pos = parse_marker(marker)[1]
    out: dict[str, object] = {"neighbours": left + right}
    out["bp_left"] = pos - parse_marker(left[-1])[1] if left else None
    out["bp_right"] = parse_marker(right[0])[1] - pos if right else None
    out["cm_left"] = round(cms[marker] - cms[left[-1]], 4) if left else None
    out["cm_right"] = round(cms[right[0]] - cms[marker], 4) if right else None
    return out


def contig_names(header: list[str]) -> dict[str, str]:
    """Map a bare chromosome label to the contig name used in a VCF header."""
    names = {}
    for line in header:
        found = re.match(r"##contig=<ID=([^,>]+)", line)
        if found:
            names[found.group(1).removeprefix("chr")] = found.group(1)
    return names


def run_bcftools(args: list[str]) -> tuple[list[str], str | None]:
    """Run bcftools; return its output lines and None, or no lines and the first stderr line."""
    try:
        done = subprocess.run(
            ["bcftools", *args], capture_output=True, text=True, check=False
        )
    except OSError as error:
        return [], f"bcftools: {error}"
    if done.returncode == 0:
        return done.stdout.splitlines(), None
    return [], (done.stderr.splitlines() or [f"exit {done.returncode}"])[0]


@functools.cache
def read_header(source: str) -> tuple[tuple[str, ...], str | None]:
    """The header lines of a VCF, BCF or URL, read once, with an error text if it failed."""
    lines, error = run_bcftools(["view", "-h", source])
    return tuple(lines), error


def format_tags(header: list[str]) -> list[str]:
    """The FORMAT tags of DP, GQ and AD that a VCF header defines, GT first."""
    return ["GT"] + [
        t for t in ("DP", "GQ", "AD") if any(f"##FORMAT=<ID={t}," in h for h in header)
    ]


def parse_record_line(line: str, tags: list[str]) -> dict[str, object]:
    """One `bcftools query` line (CHROM POS REF ALT FILTER INFO then SAMPLE|tag... cells)."""
    fields = line.split("\t")
    samples = {}
    for cell in fields[6:]:
        parts = cell.split(CELL_SEP)
        samples[parts[0]] = dict(zip(tags, parts[1:], strict=False))
    return {
        "pos": int(fields[1]),
        "ref": fields[2],
        "alt": fields[3],
        "filter": fields[4],
        "info": fields[5],
        "samples": samples,
    }


def header_samples(header: tuple[str, ...]) -> list[str]:
    """The sample names of a VCF header's `#CHROM` line."""
    for line in header:
        if line.startswith("#CHROM"):
            return line.split("\t")[9:]
    return []


def split_members(header: tuple[str, ...], members: list[str]) -> tuple[list[str], int]:
    """The members that have a sample in the header, and how many were left out."""
    have = set(header_samples(header))
    kept = [m for m in members if m in have]
    return kept, len(members) - len(kept)


def query_records(
    source: str, chrom: str, pos: int, window: int, members: list[str]
) -> tuple[list[dict[str, object]], str | None, int]:
    """Records of a VCF, BCF or URL within `window` bp of `pos`, for the given members.

    Returns the records, None or the first line of the error, and the number of members
    with no sample in the file (they are left out of the query). A contig that the file
    lacks is an error, not an empty result.
    """
    header, error = read_header(source)
    if error:
        return [], error, 0
    kept, left_out = split_members(header, members)
    names = contig_names(list(header))
    if chrom not in names:
        return [], f"contig {chrom} not in the header", left_out
    if not kept:
        return [], "no member has a sample in the header", left_out
    tags = format_tags(list(header))
    cells = f"[\\t%SAMPLE{CELL_SEP}" + CELL_SEP.join(f"%{t}" for t in tags) + "]"
    fmt = f"%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t%INFO{cells}\\n"
    region = f"{names[chrom]}:{max(pos - window, 1)}-{pos + window}"
    lines, error = run_bcftools(
        ["query", "-s", ",".join(kept), "-r", region, "-f", fmt, source]
    )
    return [parse_record_line(line, tags) for line in lines], error, left_out


def alt_alleles(rec: dict[str, object]) -> list[str]:
    return str(rec["alt"]).split(",")


def trim_alleles(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Trim the shared suffix, then the shared prefix, of REF and ALT; shift POS to match."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    shift = 0
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        shift += 1
    return pos + shift, ref, alt


def matching_allele(rec: dict[str, object], pos: int, ref: str, alt: str) -> int | None:
    """The index of the ALT allele of `rec` that is the marker `pos`, `ref`, `alt`, or None.

    Records are compared after trimming, so `AT` to `CT` at 100 matches the marker `A:C`.
    """
    for index, candidate in enumerate(alt_alleles(rec), start=1):
        if candidate.startswith("<") or candidate == "*":
            continue
        trimmed = trim_alleles(int(rec["pos"]), str(rec["ref"]), candidate)  # type: ignore[call-overload]
        if trimmed == (pos, ref, alt):
            return index
    return None


def find_matching(
    records: list[dict[str, object]], pos: int, ref: str, alt: str
) -> tuple[dict[str, object], int] | None:
    """The first record that holds the marker as one of its ALT alleles, with the index."""
    for rec in records:
        index = matching_allele(rec, pos, ref, alt)
        if index is not None:
            return rec, index
    return None


def marker_genotypes(
    records: list[dict[str, object]], pos: int, ref: str, alt: str, persons: list[str]
) -> dict[str, str]:
    """Each person's genotype at the marker as the sorted distinct allele bases, `.` if none.

    The record is the one that holds the marker among its ALT alleles (see
    `matching_allele`). Its REF is written as the marker's REF and its matching ALT as the
    marker's ALT, so a diploid `A/C` and a haploid `C` compare as allele sets and phase
    and allele numbering do not matter.
    """
    out = {p: "." for p in persons}
    found = find_matching(records, pos, ref, alt)
    if not found:
        return out
    rec, own = found
    alleles = [str(rec["ref"]), *alt_alleles(rec)]

    def base(index: int) -> str:
        return ref if index == 0 else alt if index == own else alleles[index]

    for person in persons:
        gt = str(rec["samples"].get(person, {}).get("GT", "."))  # type: ignore[attr-defined]
        parts = re.split(r"[/|]", gt)
        if all(a.isdigit() and int(a) < len(alleles) for a in parts):
            out[person] = "/".join(sorted({base(int(a)) for a in parts}))
    return out


def allele_set(genotype: str) -> frozenset[str]:
    """The allele bases of a genotype text; `.` gives the empty set."""
    return frozenset() if genotype == "." else frozenset(genotype.split("/"))


def overlaps_any(chrom: str, pos: int, intervals: pl.DataFrame) -> bool:
    """Whether `pos` (1-based) lies in a BED interval (0-based start, end exclusive)."""
    hit = intervals.filter(
        (pl.col("chrom") == chrom.removeprefix("chr"))
        & (pl.col("start") < pos)
        & (pl.col("end") >= pos)
    )
    return hit.height > 0


def read_segdup(path: Path) -> pl.DataFrame:
    """Intervals from a BED or the UCSC `genomicSuperDups` table (a leading `bin` column)."""
    raw = pl.read_csv(
        path, separator="\t", has_header=False, comment_prefix="#", infer_schema=False
    )
    first = 0 if raw.row(0)[0].startswith("chr") else 1
    return raw.select(
        pl.col(raw.columns[first]).str.replace("^chr", "").alias("chrom"),
        pl.col(raw.columns[first + 1]).cast(pl.Int64).alias("start"),
        pl.col(raw.columns[first + 2]).cast(pl.Int64).alias("end"),
    )


def family_vcf(families: Path, case: str) -> Path:
    """The family VCF of a case, under the layout of `families_prep.sbatch`."""
    if case.startswith("kg_"):
        return families / "kg" / f"{case}.bcf"
    return families / "data" / PP_VCF[case.removesuffix("_absent")]


def merlin_stem(families: Path, item: dict[str, object]) -> Path:
    """The path of an item's MERLIN files without suffix: folder, chromosome and stem."""
    chrom = str(item["chrom"])
    label = "23" if chrom == "X" else chrom
    folder = families / str(item["case"]) / f"merlin_{item['subped']}"
    return folder / f"merlin_{label}_{item['stem']}"


def collect_item(item: dict[str, object], ctx: dict[str, object]) -> dict[str, object]:
    """Evidence for one item (one case, sub-pedigree and marker) as a flat dict.

    `family_error` and `raw_error` hold the first line of the error when a read failed,
    `raw_status` is `skipped`, `ok` or `failed`, and `left_out_family` and `left_out_raw`
    count the members of the sub-pedigree that have no sample in that file.
    """
    families = Path(str(ctx["families"]))
    case, chrom = str(item["case"]), str(item["chrom"])
    marker, pos = str(item["marker"]), int(item["pos"])  # type: ignore[call-overload]
    _, _, ref, alt = parse_marker(marker)
    files = merlin_stem(families, item)
    cms = dict(read_map(files.with_suffix(".map")).iter_rows())
    genotypes = read_ped_genotypes(files.with_suffix(".ped"), files.with_suffix(".dat"))
    nbrs = neighbour_table(list(cms), cms, marker)
    members = sorted(genotypes[marker])
    persons = str(item["persons"]).split(",")
    shown = [marker, *nbrs["neighbours"]]  # type: ignore[misc]
    records, family_error, left_out = query_records(
        str(family_vcf(families, case)), chrom, pos, RECORD_WINDOW, members
    )
    n_typed, n_het = het_counts(genotypes[marker])
    out: dict[str, object] = {
        **item,
        "n_typed": n_typed,
        "n_het": n_het,
        "neighbour_genotypes": json.dumps({m: genotypes.get(m, {}) for m in shown}),
        **{k: v for k, v in nbrs.items() if k != "neighbours"},
        "family_records": json.dumps(records),
        "family_error": family_error or "",
        "left_out_family": left_out,
        "family_gt": json.dumps(marker_genotypes(records, pos, ref, alt, persons)),
        "raw_records": "[]",
        "raw_gt": "{}",
        "raw_status": "skipped",
        "raw_error": "",
        "left_out_raw": 0,
    }
    if ctx.get("raw_url") and case.startswith("kg_"):
        raw = str(ctx["raw_url"]).format(chrom=f"chr{chrom}")
        raw_records, raw_error, raw_left_out = query_records(
            raw, chrom, pos, 0, members
        )
        out["raw_records"] = json.dumps(raw_records)
        out["raw_gt"] = json.dumps(
            marker_genotypes(raw_records, pos, ref, alt, persons)
        )
        out["raw_status"] = "failed" if raw_error else "ok"
        out["raw_error"] = raw_error or ""
        out["left_out_raw"] = raw_left_out
    segdup = ctx.get("segdup")
    out["segdup"] = (
        overlaps_any(chrom, pos, segdup) if isinstance(segdup, pl.DataFrame) else None
    )
    return out


def cmd_evidence(args: argparse.Namespace) -> None:
    out = Path(args.out)
    items = read_table(out / "sample.tsv")
    ctx: dict[str, object] = {"families": args.families, "raw_url": args.raw_url}
    if args.segdup:
        ctx["segdup"] = read_segdup(Path(args.segdup))
    rows = [collect_item(item, ctx) for item in items.iter_rows(named=True)]
    pl.DataFrame(rows, infer_schema_length=None).write_csv(
        out / "evidence.tsv", separator="\t"
    )
    failed = sum(1 for r in rows if r["family_error"] or r["raw_status"] == "failed")
    print(f"evidence for {len(rows)} items, {failed} with a failed read")


# --- classify -----------------------------------------------------------------------


def deletion_end(rec: dict[str, object], alt: str) -> int | None:
    """The last position a deletion allele removes, or None when `alt` is no deletion.

    A symbolic `<DEL>` ends at INFO `END`, or else at POS plus the length of `SVLEN`.
    """
    pos, ref = int(rec["pos"]), str(rec["ref"])  # type: ignore[call-overload]
    info = str(rec["info"])
    if alt.startswith("<DEL"):
        end = re.search(r"(?:^|;)END=(\d+)", info)
        if end:
            return int(end.group(1))
        svlen = re.search(r"(?:^|;)SVLEN=(-?\d+)", info)
        return pos + abs(int(svlen.group(1))) if svlen else pos
    if alt != "*" and not alt.startswith("<") and len(alt) < len(ref):
        return pos + len(ref) - 1
    return None


def carried(gt: str) -> set[int]:
    """The non-reference allele indices in a GT string."""
    return {int(a) for a in re.split(r"[/|]", gt) if a.isdigit() and a != "0"}


def spanning_deletion(
    records: list[dict[str, object]], pos: int, persons: list[str]
) -> list[dict[str, object]]:
    """The records with a deletion allele that spans `pos` (not at `pos`) and a listed carrier."""
    hits = []
    for rec in records:
        for index, alt in enumerate(alt_alleles(rec), start=1):
            end = deletion_end(rec, alt)
            if end is None or not (int(rec["pos"]) < pos <= end):  # type: ignore[call-overload]
                continue
            cells = rec["samples"]
            if any(
                index in carried(str(cells.get(p, {}).get("GT", ""))) for p in persons
            ):  # type: ignore[attr-defined]
                hits.append(rec)
                break
    return hits


def other_allele_at_position(
    records: list[dict[str, object]], pos: int, ref: str, alt: str, members: list[str]
) -> list[dict[str, object]]:
    """The records at `pos` with an ALT allele, other than the marker's, that a member carries.

    A record that holds the marker's ALT among its ALT alleles is the marker's own record:
    it counts only when a member carries one of its other ALT alleles.
    """
    hits = []
    for rec in records:
        if int(rec["pos"]) != pos:  # type: ignore[call-overload]
            continue
        own = matching_allele(rec, pos, ref, alt)
        for person, cell in rec["samples"].items():  # type: ignore[attr-defined]
            others = carried(str(cell.get("GT", ""))) - ({own} if own else set())
            if person in members and others:
                hits.append(rec)
                break
    return hits


def allele_coding_fault(
    records: list[dict[str, object]], pos: int, ref: str, alt: str
) -> list[dict[str, object]]:
    """The records at `pos` when none holds the marker's alleles (after trimming), else none."""
    at = [r for r in records if int(r["pos"]) == pos]  # type: ignore[call-overload]
    if not at or not ref or not alt or find_matching(records, pos, ref, alt):
        return []
    return at


def depth_flags(
    records: list[dict[str, object]],
    pos: int,
    ref: str,
    alt: str,
    persons: list[str],
) -> tuple[bool, bool]:
    """(low_depth, allele_imbalance) from DP, GQ and AD of the persons at the marker's record.

    A haploid genotype (males on X) is tested like a homozygote. An AD list shorter than
    the allele index, or with missing entries, skips the AD test.
    """
    found = find_matching(records, pos, ref, alt)
    if not found:
        return False, False
    low, imbalance = False, False
    for person in persons:
        cell: dict[str, str] = found[0]["samples"].get(person, {})  # type: ignore[attr-defined]
        dp, gq = cell.get("DP", "."), cell.get("GQ", ".")
        low |= (dp.isdigit() and int(dp) < MIN_DP) or (
            gq.isdigit() and int(gq) < MIN_GQ
        )
        ad = [int(a) if a.isdigit() else None for a in cell.get("AD", "").split(",")]
        total = sum(a for a in ad if a is not None)
        parts = re.split(r"[/|]", cell.get("GT", ""))
        if not parts or not all(a.isdigit() for a in parts) or total == 0:
            continue
        a0, a1 = int(parts[0]), int(parts[-1])
        if max(a0, a1) >= len(ad) or ad[a0] is None or ad[a1] is None:
            continue
        if a0 != a1:
            imbalance |= min(ad[a0], ad[a1]) / total < MIN_HET_FRACTION  # type: ignore[type-var]
        else:
            imbalance |= (total - ad[a0]) / total >= MAX_HOM_OTHER  # type: ignore[operator]
    return low, imbalance


def is_indel_allele(rec: dict[str, object], allele: str) -> bool:
    """Whether an ALT allele is symbolic, `*`, or differs in length from REF."""
    return (
        allele.startswith("<") or allele == "*" or len(allele) != len(str(rec["ref"]))
    )


def nearby_indel(
    records: list[dict[str, object]], pos: int, members: list[str]
) -> tuple[bool, bool]:
    """(carried, uncarried): indel alleles within INDEL_WINDOW bp that a member carries, or not.

    SNV alleles never count, so the marker's own SNV allele is left out. The marker's own
    record counts through its indel alleles (for example `A G,AG`).
    """
    carried_hit, uncarried = False, False
    for rec in records:
        if abs(int(rec["pos"]) - pos) > INDEL_WINDOW:  # type: ignore[call-overload]
            continue
        for index, allele in enumerate(alt_alleles(rec), start=1):
            if not is_indel_allele(rec, allele):
                continue
            cells = rec["samples"]
            if any(
                index in carried(str(cell.get("GT", "")))
                for person, cell in cells.items()  # type: ignore[attr-defined]
                if person in members
            ):
                carried_hit = True
            else:
                uncarried = True
    return carried_hit, uncarried


def describe_record(rec: dict[str, object]) -> str:
    """A record and the genotypes of its samples, for the report."""
    cells = rec["samples"]
    gts = ", ".join(f"{p}={c.get('GT', '.')}" for p, c in cells.items())  # type: ignore[attr-defined]
    return f"{rec['pos']} {rec['ref']}>{rec['alt']} {rec['filter']} ({gts})"


def pipeline_hits(row: dict[str, object]) -> dict[str, list[dict[str, object]]]:
    """The family records that fire each pipeline-fault rule for an item."""
    marker, pos = str(row["marker"]), int(row["pos"])  # type: ignore[call-overload]
    _, _, ref, alt = parse_marker(marker)
    persons = str(row["persons"]).split(",")
    family = json.loads(str(row["family_records"]))
    members = sorted(
        next(iter(json.loads(str(row["neighbour_genotypes"])).values()), {})
    )
    return {
        "pipeline_allele_coding": allele_coding_fault(family, pos, ref, alt),
        "pipeline_deletion": spanning_deletion(family, pos, persons),
        "pipeline_selection": other_allele_at_position(family, pos, ref, alt, members),
    }


def pipeline_detail(row: dict[str, object]) -> str:
    """For each pipeline rule that fires: the record and the genotypes that fired it."""
    parts = []
    for rule, records in pipeline_hits(row).items():
        if records:
            parts.append(f"{rule}: " + " | ".join(describe_record(r) for r in records))
    return "; ".join(parts)


def raw_comparison(
    row: dict[str, object], persons: list[str]
) -> tuple[bool, bool, bool]:
    """(raw_call_missing, panel_differs_from_raw, raw_no_matching_record).

    Only when the raw read worked. With no raw record that holds the marker (after
    trimming) only the third is true and the comparison is skipped. Otherwise a missing
    raw genotype while the panel has one is `raw_call_missing`, and two present genotypes
    with different allele sets are `panel_differs_from_raw`.
    """
    if row.get("raw_status") != "ok":
        return False, False, False
    _, pos, ref, alt = parse_marker(str(row["marker"]))
    raw_records = json.loads(str(row.get("raw_records") or "[]"))
    if not find_matching(raw_records, pos, ref, alt):
        return False, False, True
    family = json.loads(str(row.get("family_gt") or "{}"))
    raw = json.loads(str(row.get("raw_gt") or "{}"))
    pairs = [(family.get(p, "."), raw.get(p, ".")) for p in persons]
    missing = any(r == "." and f != "." for f, r in pairs)
    differs = any(
        r != "." and f != "." and allele_set(r) != allele_set(f) for f, r in pairs
    )
    return missing, differs, False


def het_counts(genotypes: dict[str, str]) -> tuple[int, int]:
    """(typed members, heterozygous members) from MERLIN `a/b` genotypes; 0 is untyped."""
    typed = [g.split("/") for g in genotypes.values() if "0" not in g.split("/")]
    return len(typed), sum(1 for a in typed if len(a) == 2 and a[0] != a[1])


def classify_item(row: dict[str, object]) -> tuple[str, list[str]]:
    """The cause of one item and every rule that fired, from the rules in the module doc."""
    marker, pos = str(row["marker"]), int(row["pos"])  # type: ignore[call-overload]
    _, _, ref, alt = parse_marker(marker)
    persons = str(row["persons"]).split(",")
    family = json.loads(str(row["family_records"]))
    raw = json.loads(str(row.get("raw_records") or "[]"))
    members = sorted(
        next(iter(json.loads(str(row["neighbour_genotypes"])).values()), {})
    )
    fired = {rule: bool(hits) for rule, hits in pipeline_hits(row).items()}
    missing, differs, no_match = raw_comparison(row, persons)
    fired["raw_call_missing"], fired["panel_differs_from_raw"] = missing, differs
    source = raw if find_matching(raw, pos, ref, alt) else family
    low, imbalance = depth_flags(source, pos, ref, alt, persons)
    fired["low_depth"] = low
    fired["allele_imbalance"] = imbalance
    typed, het = int(row.get("n_typed") or 0), int(row.get("n_het") or 0)
    fired["all_typed_heterozygous"] = typed >= MIN_TYPED_HET and het == typed
    near, near_uncarried = nearby_indel(family, pos, members)
    fired["nearby_indel"] = near
    fired["segmental_duplication"] = bool(row.get("segdup"))
    fired["person_cluster"] = int(row.get("person_run_max") or 1) >= CLUSTER_MIN
    fired["raw_no_matching_record"] = no_match
    fired["nearby_indel_uncarried"] = near_uncarried
    flags = [name for name, hit in fired.items() if hit]
    causes = [f for f in flags if f not in FLAG_ONLY]
    if row.get("family_error"):
        return "evidence_failed", ["evidence_failed", *flags]
    if causes:
        return causes[0], flags
    return (
        "evidence_failed" if row.get("raw_status") == "failed" else "unexplained"
    ), flags


def person_detail(row: dict[str, object]) -> str:
    """Per unlikely person: panel and raw genotype, with DP, GQ and AD of the raw call."""
    family = json.loads(str(row.get("family_gt") or "{}"))
    raw = json.loads(str(row.get("raw_gt") or "{}"))
    _, pos, ref, alt = parse_marker(str(row["marker"]))
    found = find_matching(
        json.loads(str(row.get("raw_records") or "[]")), pos, ref, alt
    )
    cells = found[0]["samples"] if found else {}
    parts = []
    for person in str(row["persons"]).split(","):
        c = cells.get(person, {})  # type: ignore[attr-defined]
        parts.append(
            f"{person}: panel {family.get(person, '.')}, raw {raw.get(person, '.')}, "
            f"DP {c.get('DP', '.')}, GQ {c.get('GQ', '.')}, AD {c.get('AD', '.')}"
        )
    return "; ".join(parts)


def cmd_classify(args: argparse.Namespace) -> None:
    out = Path(args.out)
    evidence = read_table(out / "evidence.tsv")
    causes, flags = [], []
    for row in evidence.iter_rows(named=True):
        cause, fired = classify_item(row)
        causes.append(cause)
        flags.append(",".join(fired))
    result = evidence.with_columns(
        pl.Series("cause", causes), pl.Series("flags", flags)
    )
    result.write_csv(out / "classified.tsv", separator="\t")
    print(result["cause"].value_counts().sort("cause"))


# --- report -------------------------------------------------------------------------


def cause_table(classified: pl.DataFrame) -> pl.DataFrame:
    """Items by cause (rows) and group (columns), as counts with the share of the group."""
    labelled = classified.with_columns(
        pl.col("case").map_elements(group_of, return_dtype=pl.String).alias("group")
    )
    totals = dict(labelled.group_by("group").len().iter_rows())
    counts = labelled.group_by("cause", "group").len()
    shares = counts.with_columns(
        (
            pl.col("len").cast(pl.String)
            + " ("
            + (pl.col("len") / pl.col("group").replace_strict(totals) * 100)
            .round(1)
            .cast(pl.String)
            + "%)"
        ).alias("n")
    )
    return (
        shares.pivot(on="group", index="cause", values="n").fill_null("0").sort("cause")
    )


def cmd_report(args: argparse.Namespace) -> None:
    out = Path(args.out)
    classified = read_table(out / "classified.tsv")
    by_case = read_table(out / "counts_by_case.tsv")
    unlikely = read_table(out / "unlikely.tsv")
    labelled = by_case.with_columns(
        pl.col("case").map_elements(group_of, return_dtype=pl.String).alias("group")
    )
    groups = (
        labelled.group_by("group")
        .agg(
            pl.col("genotypes").sum(), pl.col("markers").sum(), pl.col("selected").sum()
        )
        .with_columns(
            (pl.col("genotypes") / pl.col("selected") * 10_000)
            .round(2)
            .alias("per_10k_selected")
        )
    )
    with_rule = classified.filter(
        pl.col("flags").fill_null("").str.contains("pipeline_")
    )
    detail_rule = pl.Series(
        "record_and_genotypes",
        [pipeline_detail(r) for r in with_rule.iter_rows(named=True)],
        dtype=pl.String,
    )
    pairs = unlikely.select("case", "subped", "marker").unique().height
    marked = classified.filter(pl.col("marked"))
    failed = classified.filter(
        (pl.col("family_error").fill_null("") != "")
        | (pl.col("raw_status") == "failed")
    )
    raw_based = classified.filter(pl.col("marked") & pl.col("cause").is_in(RAW_CAUSES))
    detail = pl.Series(
        "per_person",
        [person_detail(r) for r in raw_based.iter_rows(named=True)],
        dtype=pl.String,
    )
    summary = (
        f"{unlikely.height} unlikely genotypes at {pairs} distinct (case, sub-pedigree, "
        f"marker) items; all {classified.height} were classified, {marked.height} are "
        f"marked for reading by hand, and {failed.height} had a failed read (cause "
        "`evidence_failed` unless another rule fired).\n"
    )
    show = ["item", "case", "chrom", "pos", "marker", "persons", "cause", "flags"]
    lines = [
        "# Unlikely genotypes\n",
        summary,
        "## Unlikely genotypes by group\n",
        md_table(groups.sort("group")),
        "## By case and sub-pedigree\n",
        md_table(by_case),
        "## All items by cause and group\n",
        "The first rule that fires gives the cause; see the script's module text.\n",
        md_table(cause_table(classified)),
        "## All items by case and cause\n",
        md_table(classified.group_by("case", "cause").len().sort("case", "cause")),
        "## Items with a pipeline rule\n",
        md_table(
            with_rule.select(
                "item", "case", "subped", "marker", "persons", "cause"
            ).with_columns(detail_rule)
        )
        if with_rule.height
        else "No item fired a pipeline rule.\n",
        "## Largest clusters\n",
        md_table(read_table(out / "counts_clusters.tsv").head(15)),
        "## Items with a failed read\n",
        md_table(failed.select(*show, "family_error", "raw_error"))
        if failed.height
        else "No read failed.\n",
        "## Marked items that rest on the raw call\n",
        "Causes: " + ", ".join(RAW_CAUSES) + ". Panel is the family BCF.\n",
        md_table(
            raw_based.select("item", "case", "marker", "cause").with_columns(detail)
        ),
        "## Items marked for reading by hand\n",
        md_table(marked.select(*show)),
    ]
    (out / "report.md").write_text("\n".join(lines))
    print(f"wrote {out / 'report.md'}")


# --- command line -------------------------------------------------------------------

DEFAULT_CASES = [
    "kg_chs",
    "kg_mxl1",
    "kg_mxl2",
    "pp_dv",
    "pp_dv_absent",
    "pp_dragen",
    "pp_dragen_absent",
]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    for name, func in [
        ("list", cmd_list),
        ("sample", cmd_sample),
        ("evidence", cmd_evidence),
        ("classify", cmd_classify),
        ("report", cmd_report),
    ]:
        p = sub.add_parser(name)
        p.add_argument("--out", required=True, help="working folder for the tables")
        p.set_defaults(func=func)
        if name in {"list", "evidence"}:
            p.add_argument("--families", required=True)
        if name == "list":
            p.add_argument("--cases", nargs="+", default=DEFAULT_CASES)
        if name == "sample":
            p.add_argument("--n", type=int, default=60)
            p.add_argument("--seed", type=int, default=79)
        if name == "evidence":
            p.add_argument(
                "--segdup", help="BED or UCSC genomicSuperDups table (optional)"
            )
            p.add_argument(
                "--raw-url",
                default=None,
                help=f"raw call set URL template, e.g. {RAW_URL}",
            )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
