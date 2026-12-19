# /// script
# requires-python = ">=3.12"
# dependencies = ["pylinkdatagen", "polars>=1"]
#
# [tool.uv.sources]
# pylinkdatagen = { path = "..", editable = true }
# ///
"""Compare the genotypes of r997 `vcf2linkdatagen.pl` and of `linkdatagen run` on the same VCFs.

Both programs read the same markers: the port reads a version-2 annotation, and r997
reads a legacy-format file written from it by `oracle_vcf.py annot` (A and B swapped).
At each marker, per sample, a call is one of:

  both        both programs call the sample, and the allele pairs agree or differ
  r997 only   r997 calls it and the port does not
  port only   the port calls it and r997 does not
  neither     neither calls it

The report counts each class and gives the reason where it can be known from the VCF
record: for r997 the filters of `vcf2linkdatagen.pl -vc ug` (INFO INDEL, INFO MQ,
FORMAT DP, a multi-base ALT, FORMAT GQ, a missing GT), for the port the filters of
`linkdatagen run` (FILTER, depth, GQ, REF differing from the annotation).

  uv run scripts/hg19_reader_compare.py --brlmm calls.brlmm --r997-annot annotHapMap2U.txt \\
      --reader-annot reader/annotHapMap2U.txt \\
      --fields NA12891=f1.tsv.gz NA12892=f2.tsv.gz NA12878=f3.tsv.gz \\
      --ped ceu_trio.ped --vcf v1.vcf.gz v2.vcf.gz v3.vcf.gz --annot v2.tsv.gz --pop CEU \\
      --out report.md

`--fields` files are written by `bcftools query -f` with the columns in FIELD_COLUMNS.
The BRLMM columns follow `--fields`, in the order given (the idlist order).
"""

import argparse
import gzip
from dataclasses import dataclass
from pathlib import Path

import polars as pl

FIELD_COLUMNS = [
    "chrom",
    "pos",
    "ref",
    "alt",
    "filter",
    "mq",
    "indel",
    "gt",
    "dp",
    "gq",
    "pv4",
]
"""Columns of the per-sample table: `bcftools query -f` with
'%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t%INFO/MQ\\t%INFO/INDEL\\t[%GT\\t%DP\\t%GQ]\\t%INFO/PV4\\n'."""


@dataclass(frozen=True)
class Record:
    """One VCF record of one sample, as `bcftools query` wrote it ('.' is absent)."""

    ref: str
    alt: str
    filter: str
    mq: str
    indel: str
    gt: str
    dp: str
    gq: str
    pv4: str = "."


def number(text: str) -> float | None:
    """A numeric field, or None when the field is '.' or empty."""
    try:
        return float(text)
    except ValueError:
        return None


PV4_MINIMA = (0.0001, 1e-100, 0.0, 0.0001)
"""r997's default minimum P values for the PV4 strand, base quality, mapping quality and
tail distance biases (`-minP_strandbias` and its three siblings)."""


def pv4_below_minimum(pv4: str) -> bool:
    """Whether a PV4 value ('p1,p2,p3,p4') has a P value under r997's minimum.

    r997 applies the test only when all four values are present.
    """
    values = [number(v) for v in pv4.split(",")]
    present = [v for v in values if v is not None]
    if len(values) != 4 or len(present) != 4:
        return False
    return any(v < low for v, low in zip(present, PV4_MINIMA, strict=True))


def r997_reason(
    rec: Record | None, min_mq: float = 10, min_dp: float = 10, min_gq: float = 20
) -> str:
    """Why `vcf2linkdatagen.pl -vc ug` skips a record, or '' when it keeps it.

    The tests are those of the Perl, in its order: an INDEL flag; MQ below the minimum,
    where a missing MQ reads as 0; FORMAT/DP missing or below the minimum; an ALT longer
    than one character; GQ below the minimum when present (a genotype without GQ is
    kept); a PV4 bias P value below its minimum; a `./.` genotype.
    """
    if rec is None:
        return "no record"
    if rec.indel not in (".", ""):
        return "INDEL flag"
    if (number(rec.mq) or 0.0) < min_mq:
        return "MQ below minimum or missing"
    dp = number(rec.dp)
    if dp is None:
        return "no FORMAT/DP"
    if dp < min_dp:
        return "depth below minimum"
    if len(rec.alt) > 1:
        return "ALT longer than one character"
    gq = number(rec.gq)
    if gq is not None and gq < min_gq:
        return "GQ below minimum"
    if pv4_below_minimum(rec.pv4):
        return "PV4 bias below minimum"
    if rec.gt.startswith("."):
        return "missing GT"
    return ""


def port_reason(
    rec: Record | None,
    annot_ref: str,
    annot_alt: str | None = None,
    min_dp: float = 10,
    min_gq: float = 20,
) -> str:
    """Why `linkdatagen run` has no call from a record, as far as the VCF shows.

    The tests are the documented call filters: FILTER must be PASS, '.' or RefCall,
    the depth and GQ must reach their minima, REF must equal the annotation's, and the
    GT must not be missing. A record that names ALT alleles and not the annotation's
    (`annot_alt`, when given) gives no call either. A deletion spanning the site and
    other causes are not seen here and fall to the caller's 'other'.
    """
    if rec is None:
        return "no record"
    if rec.filter not in ("PASS", ".", "RefCall"):
        return "FILTER"
    if rec.ref.upper() != annot_ref.upper():
        return "REF differs from annotation"
    if (
        annot_alt is not None
        and rec.alt != "."
        and annot_alt.upper() not in rec.alt.upper().split(",")
    ):
        return "ALT is not the annotation's"
    dp = number(rec.dp)
    if dp is not None and dp < min_dp:
        return "depth below minimum"
    gq = number(rec.gq)
    if gq is not None and gq < min_gq:
        return "GQ below minimum"
    if rec.gt.startswith("."):
        return "missing GT"
    return ""


DETAIL_COLUMNS = [
    "sample",
    "chrom",
    "pos",
    "class",
    "r997",
    "port",
    "annot_ref",
    "allele_a",
    "allele_b",
    *Record.__annotations__,
]
"""Columns of the `--details` table: one line for each call the counts do not explain."""


def annotation_alt(row: dict[str, object]) -> str:
    """The annotation's ALT allele: the one of A and B that is not REF."""
    ref, a, b = str(row["ref"]), str(row["allele_a"]), str(row["allele_b"])
    return b if a.upper() == ref.upper() else a


def needs_detail(result: dict[str, str]) -> bool:
    """Whether a call is one that the two programs disagree on with no known reason."""
    return (
        result["class"] in ("r997 only", "both, different genotype")
        or result["port"] == "other"
        or result["r997"] == "kept by filters, not coded"
    )


def detail_line(
    result: dict[str, str], row: dict[str, object], rec: Record | None
) -> str:
    """One line of the `--details` table for a call and its VCF record."""
    record = [getattr(rec, name) if rec else "" for name in Record.__annotations__]
    cells = [
        result["sample"],
        row["chrom"],
        row["pos"],
        result["class"],
        result["r997"],
        result["port"],
        row["ref"],
        row["allele_a"],
        row["allele_b"],
        *record,
    ]
    return "\t".join(str(cell) for cell in cells) + "\n"


def brlmm_bases(code: int, allele_a: str, allele_b: str) -> str | None:
    """The sorted allele pair of an r997 code (0 AA, 1 AB, 2 BB), None when missing."""
    pairs = {0: allele_a + allele_a, 1: allele_a + allele_b, 2: allele_b + allele_b}
    pair = pairs.get(code)
    return "".join(sorted(pair)) if pair else None


def port_bases(count: int, allele_a: str, allele_b: str) -> str | None:
    """The sorted allele pair from a count of allele B (the port's coding)."""
    if count < 0:
        return None
    return "".join(sorted(allele_a * (2 - count) + allele_b * count))


def agreement(r997: str | None, port: str | None) -> str:
    """The class of one sample at one site."""
    match (r997, port):
        case (None, None):
            return "neither"
        case (_, None):
            return "r997 only"
        case (None, _):
            return "port only"
        case (a, b) if a == b:
            return "both, same genotype"
        case _:
            return "both, different genotype"


def read_fields(path: Path) -> dict[tuple[str, int], Record]:
    """A sample's records by (chrom without 'chr', position); the first one wins."""
    records: dict[tuple[str, int], Record] = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            cells = line.rstrip("\n").split("\t")
            row = dict(zip(FIELD_COLUMNS, cells, strict=False))
            key = (row["chrom"].removeprefix("chr"), int(row["pos"]))
            records.setdefault(
                key, Record(**{k: row.get(k, ".") for k in Record.__annotations__})
            )
    return records


def tabulate(rows: list[dict[str, str]]) -> pl.DataFrame:
    """Counts of (sample, class, r997 reason, port reason), most common first."""
    return (
        pl.DataFrame(
            rows, schema=dict.fromkeys(["sample", "class", "r997", "port"], pl.String)
        )
        .group_by("sample", "class", "r997", "port")
        .len()
        .sort("sample", "len", descending=[False, True])
    )


def to_markdown(frame: pl.DataFrame) -> str:
    """A pipe table of a small frame."""
    head = "| " + " | ".join(frame.columns) + " |\n"
    rule = "| " + " | ".join("---" for _ in frame.columns) + " |\n"
    body = "".join(
        "| " + " | ".join(str(v) for v in row) + " |\n" for row in frame.rows()
    )
    return head + rule + body


def het_key_lost(gt: str, allele_a: str, allele_b: str) -> bool:
    """Whether `vcf2linkdatagen.pl` cannot code a heterozygote at this marker.

    The Perl sorts a heterozygous pair alphabetically and looks it up as A then B, so
    a marker whose A allele sorts after its B allele never matches (the pair becomes
    a missing call). The swap of A and B that gives r997 the B frequencies as text
    makes this happen at every marker whose allele_b sorts after allele_a.
    """
    alleles = gt.replace("|", "/").split("/")
    return len(alleles) == 2 and alleles[0] != alleles[1] and allele_a > allele_b


def port_genotypes(args: argparse.Namespace) -> tuple[pl.DataFrame, dict[str, object]]:
    """The port's markers on the run's chromosomes and its calls at every one of them.

    Unlike `oracle_vcf.called_markers`, markers without any call are kept, so a site
    that only r997 calls is still seen. The calls matrix columns follow
    `inputs.vcf_names` (`read_vcf` documents "Output columns follow `samples`").
    """
    from contextlib import ExitStack

    from pylinkdatagen.io.annotation import parse_regions
    from pylinkdatagen.io.genotypes.vcf import peek_vcfs, read_vcf
    from pylinkdatagen.io.pedigree import read_sample_names
    from pylinkdatagen.run.pipeline import (
        RunConfig,
        drop_pseudoautosomal,
        filter_chromosomes,
        match_pedigree,
        read_inputs,
    )

    config = RunConfig(
        ped=args.ped,
        vcfs=tuple(args.vcf),
        annotation=args.annot,
        pop=args.pop,
        sample_names=read_sample_names(None),
        regions=parse_regions(args.regions),
    )
    with ExitStack() as stack:
        file_samples, handles = peek_vcfs(config.vcfs, stack)
        raw = read_inputs(config, file_samples)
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
            handles=handles,
        )
    calls = {name: genotypes.calls[:, i] for i, name in enumerate(inputs.vcf_names)}
    return markers.frame, calls


HET_LOST = "r997 het lookup (A sorts after B)"

NOTE = (
    "Both programs read the same three VCFs and the same markers (the version-2 "
    "annotation). r997's `vcf2linkdatagen.pl` read a copy with A and B in alphabetical "
    "order; its codes were then recoded to the orientation of the run annotation (A and "
    "B swapped), which the port's calls are compared in. The calls are diploid on X for "
    "the male, as the calls were made.\n\n"
)


def read_all_fields(specs: list[str]) -> dict[str, dict[tuple[str, int], Record]]:
    """The per-sample record tables from `SAMPLE=table.tsv.gz` arguments, in order."""
    return {
        name: read_fields(Path(path))
        for name, path in (spec.split("=", 1) for spec in specs)
    }


def read_r997_annotation(path: Path) -> pl.DataFrame:
    """r997's annotation as chrom, pos, rs_name and its A and B alleles."""
    return pl.read_csv(
        path, separator="\t", comment_prefix="#", infer_schema_length=0
    ).select(
        pl.col("Chrom").str.replace("^chr", "").alias("chrom"),
        pl.col("physical_position_build37").cast(pl.Int64).alias("pos"),
        pl.col("rs_name"),
        pl.col("A").alias("r_a"),
        pl.col("B").alias("r_b"),
    )


def read_reader_annotation(path: Path) -> pl.DataFrame:
    """The annotation r997's reader saw, as rs_name and its A and B alleles."""
    return pl.read_csv(
        path, separator="\t", comment_prefix="#", infer_schema_length=0
    ).select(pl.col("rs_name"), pl.col("A").alias("rd_a"), pl.col("B").alias("rd_b"))


def read_brlmm(path: Path, samples: list[str]) -> pl.DataFrame:
    """r997's BRLMM calls: one rs_name column and one column for each sample."""
    return pl.read_csv(
        path,
        separator="\t",
        has_header=False,
        infer_schema_length=0,
        new_columns=["rs_name", *samples],
    )


def join_sites(
    frame: pl.DataFrame,
    r997_annot: pl.DataFrame,
    reader: pl.DataFrame,
    brlmm: pl.DataFrame,
) -> pl.DataFrame:
    """The port's markers with r997's names, reader alleles and calls, and a row index."""
    return (
        frame.select("chrom", "pos", "ref", "allele_a", "allele_b")
        .with_columns(pl.col("pos").cast(pl.Int64), pl.arange(0, pl.len()).alias("i"))
        .join(r997_annot, on=["chrom", "pos"], how="left")
        .join(reader, on="rs_name", how="left")
        .join(brlmm, on="rs_name", how="left")
    )


def r997_bases(row: dict[str, object], sample: str) -> str | None:
    """r997's genotype of a sample at a site, or None when it made no call."""
    code = row.get(sample)
    if code is None or int(str(code)) < 0:
        return None
    return brlmm_bases(int(str(code)), str(row["r_a"]), str(row["r_b"]))


def r997_missing_reason(rec: Record | None, row: dict[str, object]) -> str:
    """Why r997 made no call at a site where the record is as given."""
    reason = r997_reason(rec)
    if not reason and rec and het_key_lost(rec.gt, str(row["rd_a"]), str(row["rd_b"])):
        reason = HET_LOST
    return reason or "kept by filters, not coded"


def classify_call(
    row: dict[str, object], sample: str, port_call: int, rec: Record | None
) -> dict[str, str]:
    """The class of one sample's call at one site, with each reader's reason."""
    r_bases = r997_bases(row, sample)
    p_bases = port_bases(port_call, str(row["allele_a"]), str(row["allele_b"]))
    port_why = ""
    if not p_bases:
        port_why = port_reason(rec, str(row["ref"]), annotation_alt(row)) or "other"
    return {
        "sample": sample,
        "class": agreement(r_bases, p_bases),
        "r997": "" if r_bases is not None else r997_missing_reason(rec, row),
        "port": port_why,
    }


def classify_sites(
    sites: pl.DataFrame,
    samples: list[str],
    fields: dict[str, dict[tuple[str, int], Record]],
    port_calls: dict[str, object],
) -> tuple[list[dict[str, str]], list[str]]:
    """The class of every sample's call at every site, and the detail lines."""
    rows: list[dict[str, str]] = []
    details: list[str] = []
    for row in sites.iter_rows(named=True):
        key = (row["chrom"], row["pos"])
        for sample in samples:
            rec = fields[sample].get(key)
            result = classify_call(
                row,
                sample,
                int(port_calls[sample][row["i"]]),
                rec,  # ty: ignore[not-subscriptable]
            )
            rows.append(result)
            if needs_detail(result):
                details.append(detail_line(result, row, rec))
    return rows, details


def report_text(rows: list[dict[str, str]], markers: int, r997_markers: int) -> str:
    """The Markdown report: a note, the marker counts and the table of classes."""
    return (
        "# r997 and port readers on the same VCFs\n\n"
        + NOTE
        + f"Markers in the port's annotation on the run's chromosomes: {markers:,}. "
        f"Markers in the r997 annotation: {r997_markers:,}.\n\n"
        + to_markdown(tabulate(rows))
    )


def check_het_lookup(rows: list[dict[str, str]]) -> None:
    """Stop when r997 lost calls to its heterozygote lookup."""
    lost = sum(1 for r in rows if r["r997"] == HET_LOST)
    if lost:
        raise SystemExit(
            f"{lost} calls lost to the r997 heterozygote lookup: the reader annotation "
            "is not in alphabetical order"
        )


def compare(args: argparse.Namespace) -> None:
    """Join r997's BRLMM calls with the port's calls and write the report."""
    fields = read_all_fields(args.fields)
    samples = list(fields)
    r997_annot = read_r997_annotation(args.r997_annot)
    frame, port_calls = port_genotypes(args)
    sites = join_sites(
        frame,
        r997_annot,
        read_reader_annotation(args.reader_annot),
        read_brlmm(args.brlmm, samples),
    )
    rows, details = classify_sites(sites, samples, fields, port_calls)
    if args.details:
        Path(args.details).write_text(
            "\t".join(DETAIL_COLUMNS) + "\n" + "".join(details)
        )
    text = report_text(rows, frame.height, r997_annot.height)
    Path(args.out).write_text(text)
    print(text)
    check_het_lookup(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--brlmm", type=Path, required=True)
    parser.add_argument("--r997-annot", type=Path, required=True)
    parser.add_argument("--reader-annot", type=Path, required=True)
    parser.add_argument(
        "--fields", nargs="+", required=True, help="SAMPLE=table.tsv.gz"
    )
    parser.add_argument("--ped", type=Path, required=True)
    parser.add_argument("--vcf", type=Path, nargs="+", required=True)
    parser.add_argument("--annot", type=Path, required=True)
    parser.add_argument("--pop", default="CEU")
    parser.add_argument("--regions", default="22,X")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--details", type=Path, help="table of the calls the counts do not explain"
    )
    compare(parser.parse_args())


if __name__ == "__main__":
    main()
