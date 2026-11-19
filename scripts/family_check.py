# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1"]
# ///
"""Helpers for validating `linkdatagen run` on public multi-generation WGS families.

`scripts/annotation/validate_families.sbatch` uses these on the CEPH 1463 Platinum
Pedigree (open-access members) and on three-generation 1000 Genomes families:

  uv run scripts/family_check.py ped --ped CEPH1463.ped --samples vcf_samples.txt \\
      --fid 1463 --out fam.ped
  uv run scripts/family_check.py subped --merlin RUN/merlin --keep fam_core.ped \\
      --out RUN/merlin_core
  uv run scripts/family_check.py plant --ped fam.ped --viterbi viterbi.csv.gz --out trait
  uv run scripts/family_check.py lodcheck --lods lods.tsv --expected trait/dominant.tsv \\
      --loci trait/loci.tsv --model dominant
  uv run scripts/family_check.py concordance --a A/in --b B/in --ped-a A.ped --ped-b B.ped
  uv run scripts/family_check.py counts --run case=RUN/run.json --time case=RUN.time
  uv run scripts/family_check.py usage --time "step=step.time" ...

`ped` writes a six-column pedigree of the individuals present in the VCF, so that
members whose data are not open access are left out. `subped` copies a run's MERLIN
files keeping only some individuals, for pedigrees too large for MERLIN as a whole.
`plant` reads the Platinum Pedigree inheritance table (which of the father's haplotypes,
A or B, and the mother's, C or D, each child inherited in each segment) and assigns a
dominant and a recessive trait to the children, each segregating with one segment. It
also writes every autosomal segment where the same children share the same pattern;
a fully penetrant model's LOD reaches its maximum there and nowhere else. `lodcheck`
compares the intervals within 0.1 of a MERLIN curve's maximum with those segments.
`concordance` compares the called genotypes of two `oracle_vcf.py inputs` directories
for the samples they share, for example the same family called by two pipelines.
`counts` tabulates the marker counts of `linkdatagen run` outputs, with the wall time
and peak memory from `/usr/bin/time -v` when given; `usage` tabulates such logs alone.
"""

import argparse
import json
import re
import shutil
import sys
from pathlib import Path

import polars as pl

AUTOSOMES = [str(c) for c in range(1, 23)]
PEAK_MARGIN = 0.1
MISSING = -1


# --- pedigrees ----------------------------------------------------------------------


def read_ped(path: Path) -> pl.DataFrame:
    """The first six columns of a whitespace-separated pedigree, `NA` read as `0`."""
    rows = [line.split()[:6] for line in path.read_text().splitlines() if line.strip()]
    frame = pl.DataFrame(
        rows, schema=["fid", "iid", "father", "mother", "sex", "status"], orient="row"
    )
    return frame.with_columns(pl.col("father", "mother").replace("NA", "0"))


def write_ped(frame: pl.DataFrame, path: Path) -> None:
    lines = [" ".join(row) for row in frame.iter_rows()]
    path.write_text("\n".join(lines) + "\n")


def keep_individuals(frame: pl.DataFrame, keep: set[str]) -> pl.DataFrame:
    """Rows for `keep`, with parents outside `keep` set to 0.

    A pedigree needs both parents or neither, so keeping one parent and not the other
    is an error.
    """
    kept = frame.filter(pl.col("iid").is_in(keep))
    father_in = pl.col("father").is_in(keep)
    mother_in = pl.col("mother").is_in(keep)
    half = kept.filter(
        (father_in & ~mother_in & (pl.col("mother") != "0"))
        | (mother_in & ~father_in & (pl.col("father") != "0"))
    )
    if not half.is_empty():
        raise SystemExit(f"only one parent kept for {', '.join(half['iid'])}")
    return kept.with_columns(
        father=pl.when(father_in).then("father").otherwise(pl.lit("0")),
        mother=pl.when(mother_in).then("mother").otherwise(pl.lit("0")),
    )


def write_family(args: argparse.Namespace) -> None:
    """Pedigree of the individuals in `--samples`, under one family ID."""
    samples = set(args.samples.read_text().split())
    frame = keep_individuals(read_ped(args.ped), samples)
    frame = frame.with_columns(fid=pl.lit(args.fid), status=pl.lit("0"))
    write_ped(frame, args.out)
    missing = sorted(samples - set(frame["iid"]))
    print(f"{frame.height} individuals; VCF samples not in the pedigree: {missing}")


def trim_merlin(args: argparse.Namespace) -> None:
    """Copy MERLIN files, keeping the pedigree rows of `--keep` individuals."""
    keep = set(read_ped(args.keep)["iid"])
    args.out.mkdir(parents=True, exist_ok=True)
    for path in sorted(args.merlin.glob("merlin_*")):
        if path.suffix in (".dat", ".map", ".freq"):
            shutil.copy(path, args.out / path.name)
        elif path.suffix == ".ped":
            rows = [line.split() for line in path.read_text().splitlines() if line]
            lines = []
            for f in rows:
                if f[1] not in keep:
                    continue
                if f[2] not in keep or f[3] not in keep:
                    f[2] = f[3] = "0"
                lines.append(" ".join(f))
            (args.out / path.name).write_text("\n".join(lines) + "\n")


# --- planted traits -----------------------------------------------------------------


def read_viterbi(path: Path) -> pl.DataFrame:
    """The inheritance table, autosomes only, chromosome names without `chr`."""
    frame = pl.read_csv(path, infer_schema=False)
    frame = frame.with_columns(
        chrom=pl.col("CHROM").str.strip_prefix("chr"),
        start=pl.col("start").cast(pl.Int64),
        end=pl.col("end").cast(pl.Int64),
    ).drop("CHROM")
    return frame.filter(pl.col("chrom").is_in(AUTOSOMES))


def nuclear_family(
    ped: pl.DataFrame, viterbi: pl.DataFrame
) -> tuple[str, str, list[str]]:
    """Father, mother and children of the inheritance table, as named in `ped`."""
    parents = ped.filter(pl.col("iid").is_in(viterbi.columns))
    children = parents.filter(pl.col("father") != "0", pl.col("mother") != "0")
    couples = children.select("father", "mother").unique()
    couples = couples.filter(
        pl.col("father").is_in(viterbi.columns), pl.col("mother").is_in(viterbi.columns)
    )
    if couples.height != 1:
        raise SystemExit(f"expected one couple in the inheritance table, got {couples}")
    father, mother = couples.row(0)
    kids = (
        children.filter(pl.col("father") == father, pl.col("mother") == mother)["iid"]
        .sort()
        .to_list()
    )
    return father, mother, kids


def carriers(row: dict[str, str], kids: list[str], pattern: str) -> frozenset[str]:
    """Children whose code (paternal then maternal haplotype) contains `pattern`.

    A one-letter pattern matches either position; a two-letter one matches both.
    """
    if len(pattern) == 1:
        return frozenset(k for k in kids if pattern in row[k])
    return frozenset(k for k in kids if row[k] == pattern)


MODELS = {
    # Patterns whose carriers could explain the trait: any one paternal haplotype for a
    # dominant trait (the mother is unaffected), any pair of haplotypes for a recessive.
    "dominant": ("A", "B"),
    "recessive": ("AC", "AD", "BC", "BD"),
}


def choose_segment(
    viterbi: pl.DataFrame, kids: list[str], pattern: str, avoid: set[str]
) -> dict:
    """The longest segment where 2 to n-1 children carry `pattern`, off `avoid` chromosomes."""
    best = None
    for row in viterbi.iter_rows(named=True):
        hit = carriers(row, kids, pattern)
        if row["chrom"] in avoid or not 2 <= len(hit) <= len(kids) - 1:
            continue
        if best is None or row["end"] - row["start"] > best["end"] - best["start"]:
            best = {**row, "affected": hit}
    if best is None:
        raise SystemExit(f"no segment with 2 to {len(kids) - 1} carriers of {pattern}")
    return best


def matching_segments(
    viterbi: pl.DataFrame, kids: list[str], affected: frozenset[str], model: str
) -> pl.DataFrame:
    """Merged intervals where some pattern's carriers are exactly `affected`.

    Consecutive matching segments are joined across the gap between them.
    """
    rows: list[dict] = []
    previous: tuple[str, bool] = ("", False)
    for row in viterbi.sort("chrom", "start").iter_rows(named=True):
        match = any(carriers(row, kids, p) == affected for p in MODELS[model])
        if match and previous == (row["chrom"], True):
            rows[-1]["end"] = row["end"]
        elif match:
            rows.append({k: row[k] for k in ("chrom", "start", "end")})
        previous = (row["chrom"], match)
    schema = {"chrom": pl.String, "start": pl.Int64, "end": pl.Int64}
    return pl.DataFrame(rows, schema=schema)


def trait_pedigree(
    ped: pl.DataFrame,
    father: str,
    mother: str,
    kids: list[str],
    affected: frozenset[str],
    model: str,
) -> pl.DataFrame:
    """The parents, children and grandparents, with a planted affection status.

    For a dominant trait the father is affected and the mother not; for a recessive
    one both parents are unaffected carriers. Unaffected children are coded 1 and
    grandparents 0 (unknown).
    """
    by_iid = {r["iid"]: r for r in ped.iter_rows(named=True)}
    grandparents = {
        by_iid[p][g] for p in (father, mother) for g in ("father", "mother")
    } - {"0"}
    keep = {father, mother, *kids, *grandparents}
    status = {k: "2" if k in affected else "1" for k in kids}
    status[father] = "2" if model == "dominant" else "1"
    status[mother] = "1"
    frame = keep_individuals(ped, keep)
    return frame.with_columns(status=pl.col("iid").replace_strict(status, default="0"))


def plant(args: argparse.Namespace) -> None:
    """Planted-trait pedigrees, expected peak intervals and the chosen loci."""
    ped = read_ped(args.ped)
    viterbi = read_viterbi(args.viterbi)
    father, mother, kids = nuclear_family(ped, viterbi)
    args.out.mkdir(parents=True, exist_ok=True)
    loci = []
    avoid: set[str] = set()
    for model, pattern in (("dominant", "A"), ("recessive", "AC")):
        seg = choose_segment(viterbi, kids, pattern, avoid)
        avoid.add(seg["chrom"])
        write_ped(
            trait_pedigree(ped, father, mother, kids, seg["affected"], model),
            args.out / f"{model}.ped",
        )
        expected = matching_segments(viterbi, kids, seg["affected"], model)
        expected.write_csv(args.out / f"{model}.tsv", separator="\t")
        loci.append(
            {
                "model": model,
                "chrom": seg["chrom"],
                "start": seg["start"],
                "end": seg["end"],
                "affected": ",".join(sorted(seg["affected"])),
            }
        )
        print(
            f"{model}: chr{seg['chrom']}:{seg['start']}-{seg['end']}, affected "
            f"{', '.join(sorted(seg['affected']))}; {expected.height} matching intervals"
        )
    pl.DataFrame(loci).write_csv(args.out / "loci.tsv", separator="\t")


# --- LOD check ----------------------------------------------------------------------


def read_curve(path: Path) -> pl.DataFrame:
    """A lod_check.py lods table with each marker's position from its chr:pos:ref:alt ID."""
    frame = pl.read_csv(
        path,
        separator="\t",
        schema_overrides={"chrom": pl.String, "cm": pl.Float64, "lod": pl.Float64},
    )
    return frame.with_columns(
        pos=pl.col("marker").str.split(":").list.get(1).cast(pl.Int64)
    ).filter(pl.col("lod").is_not_null())


def peak_intervals(curve: pl.DataFrame, threshold: float) -> pl.DataFrame:
    """Runs of consecutive markers with LOD at or above `threshold`, per chromosome."""
    runs = (
        curve.sort("chrom", "pos")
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
        .agg(start=pl.col("pos").min(), end=pl.col("pos").max())
        .drop("run")
        .sort("chrom", "start")
    )


def overlap_bp(a: pl.DataFrame, b: pl.DataFrame) -> int:
    """Base pairs covered by intervals in both tables (each non-overlapping)."""
    total = 0
    for x in a.iter_rows(named=True):
        for y in b.filter(pl.col("chrom") == x["chrom"]).iter_rows(named=True):
            total += max(0, min(x["end"], y["end"]) - max(x["start"], y["start"]))
    return total


def span_bp(intervals: pl.DataFrame) -> int:
    return int((intervals["end"] - intervals["start"]).sum()) if intervals.height else 0


def lodcheck(args: argparse.Namespace) -> None:
    """Pass if the planted locus is in a peak and the peaks match the expected intervals."""
    curve = read_curve(args.lods)
    expected = pl.read_csv(
        args.expected, separator="\t", schema_overrides={"chrom": pl.String}
    )
    locus = pl.read_csv(
        args.loci, separator="\t", schema_overrides={"chrom": pl.String}
    )
    locus = locus.filter(pl.col("model") == args.model).row(0, named=True)
    top = curve["lod"].max()
    peaks = peak_intervals(curve, top - PEAK_MARGIN)
    at_locus = curve.filter(
        pl.col("chrom") == locus["chrom"],
        pl.col("pos").is_between(locus["start"], locus["end"]),
    )
    locus_lod = at_locus["lod"].max() if at_locus.height else None
    both = overlap_bp(peaks, expected)
    union = span_bp(peaks) + span_bp(expected) - both
    jaccard = both / union if union else 1.0
    in_peak = locus_lod is not None and locus_lod >= top - PEAK_MARGIN
    ok = in_peak and jaccard >= args.min_jaccard
    print(
        f"- {args.model} (chr{locus['chrom']}:{locus['start']:,}-{locus['end']:,}, "
        f"affected {locus['affected']}): max LOD {top:.3f}, at the locus "
        f"{'none' if locus_lod is None else f'{locus_lod:.3f}'}; peaks {span_bp(peaks):,} bp "
        f"in {peaks.height} intervals, expected {span_bp(expected):,} bp in "
        f"{expected.height}, Jaccard {jaccard:.3f}. {'PASS' if ok else 'FAIL'}"
    )
    if not ok:
        sys.exit(1)


# --- caller concordance -------------------------------------------------------------


def read_called(directory: Path, ped: Path) -> pl.DataFrame:
    """Long table of (id, sample, call) from an `oracle_vcf.py inputs` directory."""
    rows = read_ped(ped)
    columns = (directory / f"{ped.stem}.ws").read_text().split()
    samples = {
        int(c): iid for c, iid in zip(columns, rows["iid"], strict=True) if c != "0"
    }
    names = pl.read_csv(directory / "names.tsv", separator="\t")
    calls = pl.read_csv(
        directory / "calls.brlmm",
        separator="\t",
        has_header=False,
        infer_schema_length=0,
    )
    calls = calls.rename(
        {calls.columns[0]: "rs_name"} | {calls.columns[c]: samples[c] for c in samples}
    )
    calls = calls.join(names, on="rs_name").drop("rs_name")
    return calls.unpivot(
        index="id", variable_name="sample", value_name="call"
    ).with_columns(pl.col("call").cast(pl.Int8))


def concordance(args: argparse.Namespace) -> None:
    """Markers and genotypes two call sets share, per sample in both."""
    a = read_called(args.a, args.ped_a)
    b = read_called(args.b, args.ped_b)
    shared = sorted(set(a["sample"]) & set(b["sample"]))
    ids_a, ids_b = set(a["id"]), set(b["id"])
    print(
        f"Markers called: {args.label_a} {len(ids_a):,}, {args.label_b} {len(ids_b):,}, "
        f"both {len(ids_a & ids_b):,}. Samples in both: {len(shared)}.\n"
    )
    joined = a.filter(pl.col("sample").is_in(shared)).join(
        b.filter(pl.col("sample").is_in(shared)), on=["id", "sample"], suffix="_b"
    )
    table = (
        joined.group_by("sample")
        .agg(
            both=((pl.col("call") != MISSING) & (pl.col("call_b") != MISSING)).sum(),
            only_a=((pl.col("call") != MISSING) & (pl.col("call_b") == MISSING)).sum(),
            only_b=((pl.col("call") == MISSING) & (pl.col("call_b") != MISSING)).sum(),
            discordant=(
                (pl.col("call") != MISSING)
                & (pl.col("call_b") != MISSING)
                & (pl.col("call") != pl.col("call_b"))
            ).sum(),
        )
        .sort("sample")
    )
    print(
        f"| sample | called in both | {args.label_a} only | {args.label_b} only "
        "| discordant | rate |"
    )
    print("| --- | ---: | ---: | ---: | ---: | ---: |")
    for r in table.iter_rows(named=True):
        rate = r["discordant"] / r["both"] if r["both"] else 0.0
        print(
            f"| {r['sample']} | {r['both']:,} | {r['only_a']:,} | {r['only_b']:,} "
            f"| {r['discordant']:,} | {rate:.2e} |"
        )


# --- run counts ---------------------------------------------------------------------


def labelled_paths(specs: list[str]) -> dict[str, Path]:
    """`LABEL=PATH` options as a mapping, in the order given."""
    paths: dict[str, Path] = {}
    for spec in specs:
        label, sep, path = spec.partition("=")
        if not sep or not label:
            raise SystemExit(f"expected LABEL=PATH, got {spec}")
        paths[label] = Path(path)
    return paths


def run_counts(path: Path) -> list[str]:
    """Samples, called, after Mendel, Mendel errors, selected and imputed calls."""
    run = json.loads(path.read_text())
    markers = run["markers"]
    counts = [
        markers["called"],
        markers["after_mendel"],
        run["mendel_errors"],
        markers["selected"],
        run["vcf"]["imputed_ref"],
    ]
    return [str(len(run["samples"]))] + [format(n, ",") for n in counts]


def wall_seconds(clock: str) -> float:
    """`/usr/bin/time -v` elapsed time (`h:mm:ss` or `m:ss.ss`) in seconds."""
    seconds = 0.0
    for part in clock.split(":"):
        seconds = seconds * 60 + float(part)
    return seconds


def time_usage(path: Path) -> list[str]:
    """Wall time in minutes and peak memory in GB from a `/usr/bin/time -v` log."""
    if not path.is_file():
        return ["", ""]
    text = path.read_text()
    clock = re.search(r"Elapsed \(wall clock\) time .*: (\S+)", text)
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)
    if clock is None or rss is None:
        return ["", ""]
    return [
        f"{wall_seconds(clock.group(1)) / 60:.1f}",
        f"{int(rss.group(1)) / 1024**2:.2f}",
    ]


def counts(args: argparse.Namespace) -> None:
    """Markdown table of marker counts per run, with time and memory if given."""
    runs = labelled_paths(args.run)
    times = labelled_paths(args.time)
    header = [
        "case",
        "samples",
        "called",
        "after Mendel",
        "Mendel errors",
        "selected",
        "imputed ref",
    ]
    if times:
        header += ["minutes", "peak GB"]
    print("| " + " | ".join(header) + " |")
    print("| --- |" + " ---: |" * (len(header) - 1))
    for label, path in runs.items():
        cells = run_counts(path) if path.is_file() else ["no run.json"] + [""] * 5
        if times:
            log = times.get(label)
            cells += time_usage(log) if log else ["", ""]
        print("| " + " | ".join([label, *cells]) + " |")


def usage(args: argparse.Namespace) -> None:
    """Markdown table of wall time and peak memory from `/usr/bin/time -v` logs."""
    print("| step | minutes | peak GB |")
    print("| --- | ---: | ---: |")
    for label, path in labelled_paths(args.time).items():
        print("| " + " | ".join([label, *time_usage(path)]) + " |")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("ped", help="Pedigree of the individuals in a VCF.")
    p.add_argument("--ped", type=Path, required=True)
    p.add_argument("--samples", type=Path, required=True, help="VCF sample names")
    p.add_argument("--fid", required=True)
    p.add_argument("--out", type=Path, required=True)
    p.set_defaults(func=write_family)
    s = sub.add_parser("subped", help="MERLIN files for some individuals only.")
    s.add_argument("--merlin", type=Path, required=True)
    s.add_argument("--keep", type=Path, required=True, help="pedigree of those kept")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(func=trim_merlin)
    t = sub.add_parser("plant", help="Planted dominant and recessive traits.")
    t.add_argument("--ped", type=Path, required=True)
    t.add_argument("--viterbi", type=Path, required=True)
    t.add_argument("--out", type=Path, required=True)
    t.set_defaults(func=plant)
    lo = sub.add_parser("lodcheck", help="Compare a LOD curve with the planted trait.")
    lo.add_argument("--lods", type=Path, required=True)
    lo.add_argument("--expected", type=Path, required=True)
    lo.add_argument("--loci", type=Path, required=True)
    lo.add_argument("--model", choices=sorted(MODELS), required=True)
    lo.add_argument("--min-jaccard", type=float, default=0.8)
    lo.set_defaults(func=lodcheck)
    c = sub.add_parser("concordance", help="Compare two called-genotype sets.")
    for flag in ("a", "b", "ped-a", "ped-b"):
        c.add_argument(f"--{flag}", type=Path, required=True)
    c.add_argument("--label-a", default="A")
    c.add_argument("--label-b", default="B")
    c.set_defaults(func=concordance)
    n = sub.add_parser("counts", help="Marker counts of linkdatagen run outputs.")
    n.add_argument("--run", action="append", required=True, metavar="LABEL=RUN_JSON")
    n.add_argument(
        "--time",
        action="append",
        default=[],
        metavar="LABEL=TIME_LOG",
        help="output of /usr/bin/time -v for that run",
    )
    n.set_defaults(func=counts)
    u = sub.add_parser("usage", help="Time and memory from /usr/bin/time -v logs.")
    u.add_argument("--time", action="append", required=True, metavar="LABEL=TIME_LOG")
    u.set_defaults(func=usage)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
