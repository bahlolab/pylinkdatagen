# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1", "liftover>=1.3"]
# ///
"""Compare parametric LOD scores from r997 on hg19 with `linkdatagen run` on GRCh38.

The Smith et al. (2011) families are run through r997 on hg19 (vcf2linkdatagen.pl,
then linkdatagen.pl with the HapMap II annotation). The same calls are then lifted
to GRCh38 and run through the port with the GRCh38 annotation, so the genotypes are
shared and only the build, marker panel and genetic map differ:

  uv run scripts/lod_check.py vcf --calls calls.brlmm --ws famA.ws --ped famA.ped \\
      --hg19 annotHapMap2U.txt --grch38 annot.tsv.gz --chain hg19ToHg38.over.chain.gz \\
      --out famA.vcf --lifted famA.lifted.tsv
  linkdatagen run --ped famA.ped --vcf famA.vcf --annot annot.tsv.gz --pop CEU ...
  uv run scripts/lod_check.py lods --merlin DIR --ped famA.ped --model recessive \\
      --out lods.tsv
  uv run scripts/lod_check.py compare --hg19 lods_r997.tsv --grch38 lods_port.tsv \\
      --lifted famA.lifted.tsv --family A >> report.md

`vcf` writes a GRCh38 VCF of the r997 calls at sites where the lifted position and
alleles (complemented when the annotation or the chain is on the minus strand) match
the annotation, and a table of every lifted marker (with alleles A and B on the
forward strand of the port's build). Without `--chain`, the positions stay on hg19 and
`--grch38` names a GRCh37 annotation, so only the marker panel and the genetic map
differ. When the annotation has a `##build=` line, `vcf` stops if it says GRCh38
without `--chain` or GRCh37 with `--chain`. `lods` adds the affection
status from the pedigree to each autosome's MERLIN files and runs MERLIN with a fully
penetrant model and a disease allele frequency of 0.0001. `compare` places both LOD
curves in the port's coordinates and compares their maxima and the intervals within 0.1
of each maximum.

`lods --runner` names a command put before `merlin` and `minx` (a `podman run` line for
the oracle image), and chromosome 23 is run with MINX. `same` checks that two LOD tables on the same markers agree, as
`scripts/oracle.py lod` does for the r997 and port outputs of one family.

`scripts/annotation/lod_check_smith.sbatch` runs the whole check on a Slurm cluster.
"""

import argparse
import gzip
import re
import shlex
import subprocess
import sys
from pathlib import Path

import polars as pl
from liftover import ChainFile

BASES, COMPLEMENTS = ["A", "C", "G", "T"], ["T", "G", "C", "A"]
MODELS = {"recessive": "0.0,0.0,1.0", "dominant": "0.0,1.0,1.0"}
MINUS_INFINITY = ["-inf", "-infinity"]
DISEASE_FREQ = "0.0001"
PEAK_MARGIN = 0.1
AUTOSOMES = [str(c) for c in range(1, 23)]
BUILD_ALIASES = {
    "grch37": "GRCh37",
    "hg19": "GRCh37",
    "b37": "GRCh37",
    "hs37": "GRCh37",
    "grch38": "GRCh38",
    "hg38": "GRCh38",
}


def read_hg19(path: Path) -> pl.DataFrame:
    """The HapMap II universal annotation's position, strand and alleles by rs name."""
    frame = pl.read_csv(path, separator="\t", comment_prefix="#", infer_schema=False)
    return frame.select(
        rs=pl.col("rs_name"),
        chrom=pl.col("Chrom").str.strip_prefix("chr"),
        pos=pl.col("physical_position_build37").cast(pl.Int64),
        strand=pl.col("Strand"),
        a=pl.col("A"),
        b=pl.col("B"),
    )


def read_calls(path: Path, ws: Path, ped: Path) -> pl.DataFrame:
    """BRLMM calls (copies of allele B, -1 missing) with columns named by IID."""
    columns = [int(x) for x in ws.read_text().split()]
    iids = [line.split()[1] for line in ped.read_text().splitlines() if line.strip()]
    calls = pl.read_csv(path, separator="\t", has_header=False, infer_schema=False)
    names = calls.columns
    return calls.select(
        pl.col(names[0]).alias("rs"),
        *[
            pl.col(names[c]).cast(pl.Int8).alias(iid)
            for iid, c in zip(iids, columns)
            if c > 0
        ],
    )


def lift(frame: pl.DataFrame, chain: Path | None) -> pl.DataFrame:
    """Add GRCh38 chromosome, position and strand; rows that do not lift are dropped.

    Without a chain the calls stay on hg19: each marker keeps its position.
    """
    if chain is None:
        return frame.with_columns(
            chrom38=pl.col("chrom"),
            pos38=pl.col("pos").cast(pl.Int64),
            chain_strand=pl.lit("+"),
        )
    lifter = ChainFile(str(chain), "hg19", "hg38", one_based=True)
    hits = [lifter[f"chr{c}"][p] for c, p in zip(frame["chrom"], frame["pos"])]
    unique = [h[0] if len(h) == 1 else (None, None, None) for h in hits]
    return frame.with_columns(
        chrom38=pl.Series([u[0] for u in unique], dtype=pl.String).str.strip_prefix(
            "chr"
        ),
        pos38=pl.Series([u[1] for u in unique], dtype=pl.Int64),
        chain_strand=pl.Series([u[2] for u in unique], dtype=pl.String),
    ).filter(pl.col("pos38").is_not_null() & (pl.col("chrom38") == pl.col("chrom")))


def complement(column: str) -> pl.Expr:
    """The complementary base of a single-base allele column."""
    return pl.col(column).str.replace_many(BASES, COMPLEMENTS)


def oriented_alleles(frame: pl.DataFrame) -> pl.DataFrame:
    """Alleles A and B on the GRCh38 forward strand."""
    flip = (pl.col("strand") == "-") ^ (pl.col("chain_strand") == "-")
    return frame.with_columns(
        a38=pl.when(flip).then(complement("a")).otherwise(pl.col("a")),
        b38=pl.when(flip).then(complement("b")).otherwise(pl.col("b")),
    )


def read_grch38_sites(path: Path, chroms: list[str]) -> pl.DataFrame:
    """Position, REF and ALT of the version-2 annotation's sites."""
    frame = pl.scan_csv(
        path, separator="\t", comment_prefix="##", infer_schema=False
    ).select(
        chrom38=pl.col("#chrom"),
        pos38=pl.col("pos").cast(pl.Int64),
        ref="ref",
        alt="alt",
    )
    return frame.filter(pl.col("chrom38").is_in(chroms)).collect()


def match_sites(lifted: pl.DataFrame, sites: pl.DataFrame) -> pl.DataFrame:
    """Lifted markers whose alleles are the annotation's REF and ALT, one per site."""
    joined = lifted.join(sites, on=["chrom38", "pos38"], how="inner")
    same = ((pl.col("a38") == pl.col("ref")) & (pl.col("b38") == pl.col("alt"))) | (
        (pl.col("a38") == pl.col("alt")) & (pl.col("b38") == pl.col("ref"))
    )
    matched = joined.filter(same)
    return matched.unique(["chrom38", "pos38"], keep="none")


def genotype(alt_copies: int | None) -> str:
    """A VCF GT string from a count of ALT alleles."""
    return {0: "0/0", 1: "0/1", 2: "1/1"}.get(alt_copies, "./.")


def vcf_lines(matched: pl.DataFrame, samples: list[str]) -> list[str]:
    """Header and records of a GRCh38 VCF of the calls."""
    header = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        *[f"##contig=<ID=chr{c}>" for c in AUTOSOMES + ["X"]],
        "\t".join(
            [
                "#CHROM",
                "POS",
                "ID",
                "REF",
                "ALT",
                "QUAL",
                "FILTER",
                "INFO",
                "FORMAT",
                *samples,
            ]
        ),
    ]
    order = {c: i for i, c in enumerate(AUTOSOMES + ["X"])}
    rows = sorted(
        matched.iter_rows(named=True),
        key=lambda r: (order.get(r["chrom38"], 99), r["pos38"]),
    )
    records = []
    for row in rows:
        b_is_alt = row["b38"] == row["alt"]
        gts = []
        for s in samples:
            k = row[s]
            alt = None if k is None or k < 0 else (k if b_is_alt else 2 - k)
            gts.append(genotype(alt))
        records.append(
            "\t".join(
                [
                    f"chr{row['chrom38']}",
                    str(row["pos38"]),
                    row["rs"],
                    row["ref"],
                    row["alt"],
                    ".",
                    "PASS",
                    ".",
                    "GT",
                    *gts,
                ]
            )
        )
    return header + records


def canonical_build(text: str) -> str | None:
    """`GRCh37` or `GRCh38` for a build name or alias (`hg38`, `GRCh38.p14`), else None.

    The aliases are those of `pylinkdatagen.chromosomes.canonical_build`; case and a
    patch suffix do not matter.
    """
    found = re.match(r"[a-z]+\d+", text.strip().lower())
    return BUILD_ALIASES.get(found[0]) if found else None


def annotation_build(path: Path) -> str | None:
    """The build named in the `##build=` line of a version-2 annotation, or None.

    The name is turned to `GRCh37` or `GRCh38`; an unknown name gives None. The file
    can be gzip or plain text. Only the leading `##` lines are read.
    """
    with open(path, "rb") as raw:
        gzipped = raw.read(2) == b"\x1f\x8b"
    with gzip.open(path, "rt") if gzipped else open(path) as handle:
        for line in handle:
            if not line.startswith("##"):
                return None
            if line.startswith("##build="):
                return canonical_build(line.removeprefix("##build="))
    return None


def check_build_matches_chain(build: str | None, chain: Path | None) -> None:
    """Stop when the annotation's build does not fit the use of `--chain`."""
    if build is None and chain is None:
        raise SystemExit(
            "the build of the annotation is not known: give --chain for a GRCh38 "
            "annotation, or add a ##build=GRCh37 line to a GRCh37 annotation"
        )
    if build == "GRCh38" and chain is None:
        raise SystemExit(
            "the annotation is GRCh38, so hg19 positions would not match it: "
            "give --chain, or a GRCh37 annotation"
        )
    if build == "GRCh37" and chain is not None:
        raise SystemExit(
            "the annotation is GRCh37 and --chain lifts to GRCh38: "
            "drop --chain, or give a GRCh38 annotation"
        )


def write_vcf(args: argparse.Namespace) -> None:
    """Lift r997's hg19 calls to GRCh38 and write them as a VCF."""
    check_build_matches_chain(annotation_build(args.grch38), args.chain)
    calls = read_calls(args.calls, args.ws, args.ped)
    samples = calls.columns[1:]
    markers = read_hg19(args.hg19).join(calls, on="rs", how="inner")
    lifted = oriented_alleles(lift(markers, args.chain))
    sites = read_grch38_sites(args.grch38, AUTOSOMES + ["X"])
    matched = match_sites(lifted, sites)
    args.out.write_text("\n".join(vcf_lines(matched, samples)) + "\n")
    lifted.select("rs", "chrom", "pos", "chrom38", "pos38", "a38", "b38").write_csv(
        args.lifted, separator="\t"
    )
    print(
        f"{markers.height} called markers, {lifted.height} lifted, "
        f"{matched.height} matched GRCh38 annotation sites",
        file=sys.stderr,
    )


def affection(ped: Path) -> dict[tuple[str, str], str]:
    """Affection status (column 6) by (FID, IID)."""
    rows = [line.split() for line in ped.read_text().splitlines() if line.strip()]
    return {(r[0], r[1]): r[5] for r in rows}


def merlin_stem(merlin: Path, chrom: str) -> Path:
    """The prefix of one chromosome's MERLIN files, e.g. DIR/merlin_1_famA."""
    found = sorted(merlin.glob(f"merlin_{chrom}_*.dat"))
    if len(found) != 1:
        raise SystemExit(
            f"expected one merlin_{chrom}_*.dat in {merlin}, found {found}"
        )
    return found[0].with_suffix("")


def with_affection(stem: Path, status: dict[tuple[str, str], str], work: Path) -> Path:
    """Copy one chromosome's .dat and .ped into `work` with a disease column added."""
    out = work / stem.name
    dat = stem.with_suffix(".dat").read_text()
    out.with_suffix(".dat").write_text("A disease\n" + dat)
    lines = []
    for line in stem.with_suffix(".ped").read_text().splitlines():
        f = line.split()
        lines.append(" ".join([*f[:5], status.get((f[0], f[1]), "0"), *f[5:]]))
    out.with_suffix(".ped").write_text("\n".join(lines) + "\n")
    return out


def run_merlin(
    stem: Path,
    work: Path,
    model: Path,
    runner: tuple[str, ...] = (),
    program: str = "merlin",
) -> Path:
    """Parametric MERLIN (or MINX on X) at each marker; returns the -parametric.tbl table.

    `runner` is a command put before the program, for example a `podman run` line.
    """
    disease = work / stem.name
    cmd = [
        *runner,
        program,
        "-d",
        f"{disease}.dat",
        "-p",
        f"{disease}.ped",
        "-f",
        f"{stem}.freq",
        "-m",
        f"{stem}.map",
        "--model",
        str(model),
        "--markerNames",
        "--tabulate",
        "--prefix",
        str(disease),
    ]
    with open(f"{disease}.out", "w") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    return Path(f"{disease}-parametric.tbl")


def read_lods(table: Path) -> pl.DataFrame:
    """Chromosome, cM, marker and LOD from a MERLIN parametric table.

    MERLIN's text for minus infinity (`-INF` or `-INFINITY`) becomes `-inf`.
    """
    frame = pl.read_csv(table, separator="\t", infer_schema=False)
    return frame.select(
        chrom=pl.col("CHR"),
        cm=pl.col("POS").cast(pl.Float64),
        marker=pl.col("LABEL"),
        lod=pl.when(pl.col("LOD").str.to_lowercase().is_in(MINUS_INFINITY))
        .then(pl.lit(float("-inf")))
        .otherwise(pl.col("LOD").cast(pl.Float64, strict=False)),
    )


def lods(args: argparse.Namespace) -> None:
    """Run MERLIN on each chosen chromosome (default all autosomes) and write one LOD table.

    Chromosome 23 (X) is run with MINX."""
    work = args.out.parent / f"{args.out.stem}_work"
    work.mkdir(parents=True, exist_ok=True)
    model = work / "model.tbl"
    model.write_text(f"disease {DISEASE_FREQ} {MODELS[args.model]} {args.model}\n")
    status = affection(args.ped)
    tables = []
    for chrom in args.chromosomes.split(","):
        stem = merlin_stem(args.merlin, chrom)
        with_affection(stem, status, work)
        runner = tuple(shlex.split(args.runner))
        program = "minx" if chrom == "23" else "merlin"
        tables.append(read_lods(run_merlin(stem, work, model, runner, program)))
    pl.concat(tables).write_csv(args.out, separator="\t")


def lod_differences(a: pl.DataFrame, b: pl.DataFrame, tolerance: float) -> pl.DataFrame:
    """Markers whose LODs in two tables on the same markers differ by more than `tolerance`.

    A marker in only one table counts as a difference. Equal values, including two
    minus infinities and two missing LODs, agree. The columns of the result are `lod_a` and `lod_b`.
    """
    joined = a.with_columns(in_a=pl.lit(True)).join(
        b.with_columns(in_b=pl.lit(True)),
        on=["chrom", "marker"],
        how="full",
        coalesce=True,
        suffix="_b",
    )
    joined = joined.rename({"lod": "lod_a", "lod_b": "lod_b"})
    both_present = pl.col("in_a").is_not_null() & pl.col("in_b").is_not_null()
    both_null = pl.col("lod_a").is_null() & pl.col("lod_b").is_null()
    close = (pl.col("lod_a") == pl.col("lod_b")) | (
        (pl.col("lod_a") - pl.col("lod_b")).abs() <= tolerance
    )
    same = both_present & (both_null | close.fill_null(False))
    return joined.filter(~same).select("chrom", "marker", "lod_a", "lod_b")


def same_lods(args: argparse.Namespace) -> None:
    """Report whether two LOD tables on the same markers agree; exit 1 if they differ."""
    schema = {"chrom": pl.String}
    table_a = pl.read_csv(args.a, separator="\t", schema_overrides=schema)
    table_b = pl.read_csv(args.b, separator="\t", schema_overrides=schema)
    differing = lod_differences(table_a, table_b, args.tolerance)
    print(
        f"markers {table_a.height} and {table_b.height}; "
        f"maximum LOD {table_a['lod'].max():.3f} and {table_b['lod'].max():.3f}; "
        f"{differing.height} differ by more than {args.tolerance}"
    )
    if differing.height:
        print(differing.head(10))
        raise SystemExit(1)


def grch38_positions(curve: pl.DataFrame, lifted: pl.DataFrame | None) -> pl.DataFrame:
    """Add each marker's GRCh38 position, from the lift table or from a chr:pos:.. ID."""
    if lifted is None:
        parts = pl.col("marker").str.split(":")
        return curve.with_columns(pos38=parts.list.get(1).cast(pl.Int64))
    table = lifted.select(marker="rs", pos38=pl.col("pos38").cast(pl.Int64))
    return curve.join(table, on="marker", how="left").filter(
        pl.col("pos38").is_not_null()
    )


def peak_intervals(curve: pl.DataFrame, threshold: float) -> pl.DataFrame:
    """Runs of consecutive markers with LOD at or above `threshold`, per chromosome."""
    runs = (
        curve.sort("chrom", "pos38")
        .with_columns(high=pl.col("lod") >= threshold)
        .with_columns(
            run=pl.col("high")
            .ne(pl.col("high").shift())
            .fill_null(True)
            .cum_sum()
            .over("chrom")
        )
    )
    return (
        runs.filter("high")
        .group_by("chrom", "run")
        .agg(
            start=pl.col("pos38").min(),
            end=pl.col("pos38").max(),
            markers=pl.len(),
            max_lod=pl.col("lod").max(),
        )
        .drop("run")
        .sort(pl.col("chrom").cast(pl.Int32), "start")
    )


def overlap_bp(a: pl.DataFrame, b: pl.DataFrame) -> int:
    """Base pairs covered by intervals in both tables."""
    total = 0
    for x in a.iter_rows(named=True):
        for y in b.filter(pl.col("chrom") == x["chrom"]).iter_rows(named=True):
            total += max(0, min(x["end"], y["end"]) - max(x["start"], y["start"]))
    return total


def span_bp(intervals: pl.DataFrame) -> int:
    """Base pairs covered by a table of non-overlapping intervals."""
    return int((intervals["end"] - intervals["start"]).sum())


def format_intervals(intervals: pl.DataFrame, min_bp: int) -> list[str]:
    """Markdown rows for intervals of at least `min_bp`."""
    big = intervals.filter((pl.col("end") - pl.col("start")) >= min_bp)
    return [
        f"| {r['chrom']} | {r['start']:,} | {r['end']:,} | {r['markers']} | "
        f"{r['max_lod']:.3f} |"
        for r in big.iter_rows(named=True)
    ]


def compare(args: argparse.Namespace) -> None:
    """Report LOD maxima and peak overlap between the hg19 and GRCh38 curves."""
    lifted = pl.read_csv(args.lifted, separator="\t", infer_schema=False)
    hg19 = grch38_positions(
        pl.read_csv(args.hg19, separator="\t", schema_overrides={"chrom": pl.String}),
        lifted,
    )
    grch38 = grch38_positions(
        pl.read_csv(args.grch38, separator="\t", schema_overrides={"chrom": pl.String}),
        None,
    )
    max19, max38 = hg19["lod"].max(), grch38["lod"].max()
    peaks19 = peak_intervals(hg19, max19 - PEAK_MARGIN)
    peaks38 = peak_intervals(grch38, max38 - PEAK_MARGIN)
    both = overlap_bp(peaks19, peaks38)
    union = span_bp(peaks19) + span_bp(peaks38) - both
    lines = [
        f"## Family {args.family}",
        "",
        (
            f"Markers: r997 {hg19.height}, port {grch38.height}. "
            f"Maximum LOD: r997 {max19:.3f}, port {max38:.3f}."
        ),
        "",
        (
            f"Peaks within {PEAK_MARGIN} of the maximum cover {span_bp(peaks19):,} bp "
            f"(r997, in the port's coordinates) and {span_bp(peaks38):,} bp (port); "
            f"{both:,} bp are shared (Jaccard {both / union if union else 1:.3f})."
        ),
        "",
    ]
    for name, peaks in (("r997", peaks19), ("port", peaks38)):
        lines += [
            f"{name} peaks of 1 Mb or more:",
            "",
            "| chrom | start | end | markers | max LOD |",
            "| --- | ---: | ---: | ---: | ---: |",
            *format_intervals(peaks, 1_000_000),
            "",
        ]
    print("\n".join(lines))


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="command", required=True)
    v = sub.add_parser("vcf", help="Lift r997 hg19 calls to a GRCh38 VCF.")
    for flag in ("calls", "ws", "ped", "hg19", "grch38", "out", "lifted"):
        v.add_argument(f"--{flag}", type=Path, required=True)
    v.add_argument(
        "--chain", type=Path, help="hg19 to GRCh38 chain; omit to stay on hg19."
    )
    v.set_defaults(func=write_vcf)
    lo = sub.add_parser("lods", help="Run parametric MERLIN on every autosome.")
    lo.add_argument("--merlin", type=Path, required=True)
    lo.add_argument("--ped", type=Path, required=True)
    lo.add_argument("--model", choices=sorted(MODELS), required=True)
    lo.add_argument("--out", type=Path, required=True)
    lo.add_argument(
        "--chromosomes",
        default=",".join(AUTOSOMES),
        help="Comma-separated chromosomes to run (default 1 to 22; 23 is X, run with MINX).",
    )
    lo.add_argument(
        "--runner",
        default="",
        help="Command put before merlin or minx, such as a podman run line (default none).",
    )
    lo.set_defaults(func=lods)
    sm = sub.add_parser(
        "same", help="Check that two LOD tables on the same markers agree."
    )
    sm.add_argument("a", type=Path)
    sm.add_argument("b", type=Path)
    sm.add_argument("--tolerance", type=float, default=0.0)
    sm.set_defaults(func=same_lods)
    c = sub.add_parser("compare", help="Compare hg19 and GRCh38 LOD curves.")
    for flag in ("hg19", "grch38", "lifted"):
        c.add_argument(f"--{flag}", type=Path, required=True)
    c.add_argument("--family", required=True)
    c.set_defaults(func=compare)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
