# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1.0", "numpy"]
# ///
"""Swap the map or the CEU frequencies between two annotations in the Smith LOD check.

`scripts/annotation/lod_check_smith.sbatch` compares r997 with its HapMap II annotation
against the port with a version-2 GRCh37 annotation (`BUILD=GRCh37`). To find out why
the two select different markers, these two steps change one thing at a time.

`annot` writes four copies of the version-2 annotation, cut down to the autosomal rows
at HapMap II positions: `control` (nothing changed), `map` (the cM columns take the
HapMap II cM, linear in position between HapMap points), `freq` (the CEU column takes
the HapMap CEU frequency of allele B, at rows whose REF and ALT are the HapMap alleles)
and `mapfreq` (both):

  uv run scripts/lod_swap.py annot --annot grch37_1kg_p3_decode2019.tsv.gz \\
      --hapmap annotHapMap2U.txt --out-dir swap/annot

`distances` copies a finished run folder (layout `fam<F>/port/merlin/merlin_*.map`) and
replaces the POSITION column of the port's MERLIN map files with the cM of another
annotation. The selected markers stay and only the distances change:

  uv run scripts/lod_swap.py distances --run lod_smith --annot swap/annot/map.tsv.gz \\
      --out lod_smith_map

The copy holds no LOD tables or reports, since they came from the old distances. Run
the LOD step and the regions step on it for each family F:

  uv run scripts/lod_check.py lods --merlin lod_smith_map/famF/port/merlin --ped ... \\
      --model ... --out lod_smith_map/famF/lods_grch38.tsv
  uv run scripts/lod_regions.py --family-dir lod_smith_map/famF --family F \\
      --out lod_smith_map/regions/famF
"""

import argparse
import gzip
import shutil
from pathlib import Path

import numpy as np
import polars as pl

AUTOSOMES = [str(c) for c in range(1, 23)]
MAP_COLUMNS = ("cm", "cm_male", "cm_female")
MIN_CORRELATION = 0.9
MAP_GLOB = "fam*/port/merlin/merlin_*.map"


def read_hapmap(path: Path) -> pl.DataFrame:
    """Read the HapMap II annotation as autosomal rows with text alleles and numeric values."""
    frame = pl.read_csv(path, separator="\t", comment_prefix="#", infer_schema=False)
    return frame.select(
        chrom=pl.col("Chrom").str.strip_prefix("chr"),
        pos=pl.col("physical_position_build37").cast(pl.Int64),
        hm_a=pl.col("A"),
        hm_b=pl.col("B"),
        hm_cm=pl.col("deCODE_genetic_map_position").cast(pl.Float64, strict=False),
        hm_ceu=pl.col("allele_frequencies_CEU").cast(pl.Float64, strict=False),
    ).filter(pl.col("chrom").is_in(AUTOSOMES))


def header_lines(path: Path) -> list[str]:
    """Return the leading `##` lines of a plain or gzip annotation, chosen by the suffix."""
    opener = gzip.open if path.suffix == ".gz" else open
    lines = []
    with opener(path, "rt") as handle:
        for line in handle:
            if not line.startswith("##"):
                break
            lines.append(line)
    return lines


def read_rows(path: Path, hapmap: pl.DataFrame) -> pl.DataFrame:
    """Return the annotation's autosomal rows at HapMap positions, as text, in file order."""
    frame = pl.scan_csv(path, separator="\t", comment_prefix="##", infer_schema=False)
    keys = hapmap.select(pl.col("chrom").alias("#chrom"), pl.col("pos").cast(pl.String))
    kept = (
        frame.with_row_index("row")
        .join(keys.lazy(), on=["#chrom", "pos"], how="semi")
        .collect(engine="streaming")
    )
    return kept.sort("row").drop("row")


def with_hapmap(rows: pl.DataFrame, hapmap: pl.DataFrame) -> pl.DataFrame:
    """Join the HapMap values to the rows and flag rows whose alleles equal HapMap's."""
    joined = rows.with_columns(pos_int=pl.col("pos").cast(pl.Int64)).join(
        hapmap,
        left_on=["#chrom", "pos_int"],
        right_on=["chrom", "pos"],
        how="left",
        maintain_order="left",
    )
    same = ((pl.col("hm_a") == pl.col("ref")) & (pl.col("hm_b") == pl.col("alt"))) | (
        (pl.col("hm_a") == pl.col("alt")) & (pl.col("hm_b") == pl.col("ref"))
    )
    return joined.with_columns(matched=same.fill_null(False))


def hapmap_cm(joined: pl.DataFrame, hapmap: pl.DataFrame) -> pl.Series:
    """Return HapMap cM at each row, linear in position between HapMap points with a value."""
    knots = hapmap.filter(pl.col("hm_cm").is_not_null())
    values = np.empty(joined.height)
    chroms = joined["#chrom"].to_numpy()
    pos = joined["pos_int"].to_numpy()
    for chrom in AUTOSOMES:
        rows = chroms == chrom
        points = knots.filter(pl.col("chrom") == chrom)
        values[rows] = np.interp(
            pos[rows], points["pos"].to_numpy(), points["hm_cm"].to_numpy()
        )
    return pl.Series("cm", values).cast(pl.String)


def hapmap_ceu() -> pl.Expr:
    """Return the HapMap CEU frequency of the annotation's allele B; the source gives allele A."""
    of_b = (
        pl.when(pl.col("allele_b") == pl.col("hm_b"))
        .then(1 - pl.col("hm_ceu"))
        .otherwise(pl.col("hm_ceu"))
        .round(6)
    )
    text = (
        pl.when(pl.col("hm_ceu").is_null())
        .then(pl.lit("NA"))
        .otherwise(of_b.cast(pl.String))
    )
    return pl.when(pl.col("matched")).then(text).otherwise(pl.col("CEU")).alias("CEU")


def write_annotation(path: Path, header: list[str], frame: pl.DataFrame) -> None:
    """Write the header lines and the table as one gzip file."""
    with gzip.open(path, "wb", compresslevel=1) as handle:
        handle.write("".join(header).encode())
        frame.write_csv(handle, separator="\t")


def compared_rows(
    joined: pl.DataFrame, new_cm: pl.Series, new_ceu: pl.Series
) -> pl.DataFrame:
    """Return the matched rows with the old and new frequency and cM as numbers."""
    return joined.with_columns(
        old=pl.col("CEU").cast(pl.Float64, strict=False),
        new=new_ceu.cast(pl.Float64, strict=False),
        old_cm=pl.col("cm").cast(pl.Float64),
        new_cm=new_cm.cast(pl.Float64),
    ).filter(pl.col("matched"))


def report_counts(joined: pl.DataFrame) -> None:
    """Print how many rows sit at HapMap positions and how many have the same alleles."""
    matched = joined.filter(pl.col("matched"))
    print(f"rows at HapMap positions: {joined.height}; same alleles: {matched.height}")
    print(f"same alleles and HapMap CEU missing: {matched['hm_ceu'].null_count()}")


def report_frequencies(both: pl.DataFrame) -> float:
    """Print how the two CEU frequencies agree and return their correlation."""
    freq = both.drop_nulls(["old", "new"])
    corr = freq.select(pl.corr("old", "new")).item()
    diff = (freq["old"] - freq["new"]).abs()
    print(f"CEU frequency, 1000 Genomes against HapMap: r = {corr:.4f}")
    print(
        f"  mean absolute difference {diff.mean():.4f}; above 0.05: {(diff > 0.05).mean():.4f}"
    )
    return corr


def report_spans(both: pl.DataFrame) -> None:
    """Print the cM span of each autosome under the two maps."""
    ends = both.group_by("#chrom", maintain_order=True).agg(
        decode2019=pl.col("old_cm").max() - pl.col("old_cm").min(),
        hapmap=pl.col("new_cm").max() - pl.col("new_cm").min(),
    )
    total = ends.select(pl.col("decode2019", "hapmap").sum()).row(0)
    print(
        f"autosomal cM span at these markers: deCODE 2019 {total[0]:.1f}, HapMap {total[1]:.1f}"
    )
    with pl.Config(tbl_rows=30):
        print(ends.with_columns(ratio=pl.col("hapmap") / pl.col("decode2019")))


def check_correlation(corr: float) -> None:
    """Stop when the HapMap frequency does not look like the frequency of allele A."""
    if corr < MIN_CORRELATION:
        raise SystemExit("The HapMap frequency does not look like allele A.")


def build_variants(
    rows: pl.DataFrame, new_cm: pl.Series, new_ceu: pl.Series
) -> dict[str, pl.DataFrame]:
    """Return the four annotation variants by name."""
    maps = [new_cm.alias(c) for c in MAP_COLUMNS if c in rows.columns]
    return {
        "control": rows,
        "map": rows.with_columns(maps),
        "freq": rows.with_columns(new_ceu),
        "mapfreq": rows.with_columns(*maps, new_ceu),
    }


def run_annot(annot: Path, hapmap_path: Path, out_dir: Path) -> None:
    """Write the four annotation variants to the output folder."""
    hapmap = read_hapmap(hapmap_path)
    header = header_lines(annot)
    rows = read_rows(annot, hapmap)
    joined = with_hapmap(rows, hapmap)
    if joined.height != rows.height:
        raise SystemExit("The HapMap join changed the row count.")
    new_cm = hapmap_cm(joined, hapmap)
    new_ceu = joined.select(hapmap_ceu()).to_series()
    report_counts(joined)
    both = compared_rows(joined, new_cm, new_ceu)
    corr = report_frequencies(both)
    check_correlation(corr)
    report_spans(both)
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, frame in build_variants(rows, new_cm, new_ceu).items():
        write_annotation(out_dir / f"{name}.tsv.gz", header, frame)
        print(f"wrote {name}: {frame.height} rows")


def read_cm(annot: Path) -> pl.DataFrame:
    """Read the marker names and cM values of an annotation."""
    return pl.read_csv(
        annot,
        separator="\t",
        comment_prefix="##",
        infer_schema=False,
        columns=["id", "cm"],
    ).with_columns(pl.col("cm").cast(pl.Float64))


def remap_map_file(map_file: Path, cm: pl.DataFrame) -> None:
    """Replace the POSITION column of one MERLIN map file with cM from the annotation."""
    table = pl.read_csv(map_file, separator="\t", infer_schema=False)
    new = table.join(
        cm, left_on="MARKER", right_on="id", how="left", maintain_order="left"
    )
    if new["cm"].null_count() or new.height != table.height:
        raise SystemExit(f"{map_file}: a marker has no cM value.")
    if not new["cm"].is_sorted():
        raise SystemExit(f"{map_file}: the new cM values are not in order.")
    new.select(
        "CHROMOSOME",
        "MARKER",
        POSITION=pl.col("cm")
        .round(4)
        .map_elements(lambda x: f"{x:.4f}", return_dtype=pl.String),
    ).write_csv(map_file, separator="\t")


def remove_stale_results(copy: Path) -> None:
    """Delete the LOD tables and reports computed from the old distances."""
    for fam in copy.glob("fam*"):
        (fam / "lods_grch38.tsv").unlink(missing_ok=True)
        shutil.rmtree(fam / "lods_grch38_work", ignore_errors=True)
    (copy / "report.md").unlink(missing_ok=True)
    shutil.rmtree(copy / "regions", ignore_errors=True)


def run_distances(run: Path, annot: Path, out: Path) -> None:
    """Copy the run folder, drop the stale results and remap every MERLIN map file."""
    if not any(run.glob(MAP_GLOB)):
        raise SystemExit(f"no file matches {MAP_GLOB} in {run}: nothing to remap")
    cm = read_cm(annot)
    shutil.copytree(run, out, symlinks=True)
    remove_stale_results(out)
    for map_file in sorted(out.glob(MAP_GLOB)):
        remap_map_file(map_file, cm)
    print("remapped", out)


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    """Read the command line."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    annot = sub.add_parser(
        "annot", help="write the control, map, freq and mapfreq annotations"
    )
    annot.add_argument("--annot", type=Path, required=True)
    annot.add_argument("--hapmap", type=Path, required=True)
    annot.add_argument("--out-dir", type=Path, required=True)
    dist = sub.add_parser(
        "distances", help="copy a run with the cM of another annotation"
    )
    dist.add_argument("--run", type=Path, required=True)
    dist.add_argument("--annot", type=Path, required=True)
    dist.add_argument("--out", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Run the chosen subcommand."""
    args = parse_args(argv)
    if args.command == "annot":
        run_annot(args.annot, args.hapmap, args.out_dir)
    else:
        run_distances(args.run, args.annot, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
