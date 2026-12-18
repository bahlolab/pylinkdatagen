# /// script
# requires-python = ">=3.12"
# dependencies = ["pylinkdatagen", "polars>=1"]
#
# [tool.uv.sources]
# pylinkdatagen = { path = "..", editable = true }
# ///
"""Compare the genotypes of r997 `vcf2linkdatagen.pl` and of `linkdatagen run` on the same VCFs.

The two programs read different annotations (the HapMap II universal file for r997, a
version-2 annotation with REF and ALT for the port), so the comparison is made at the
positions that both annotations hold. At each of them, per sample, a call is one of:

  both        both programs call the sample, and the allele pairs agree or differ
  r997 only   r997 calls it and the port does not
  port only   the port calls it and r997 does not
  neither     neither calls it

The report counts each class and gives the reason where it can be known from the VCF
record: for r997 the filters of `vcf2linkdatagen.pl -vc ug` (INFO INDEL, INFO MQ,
FORMAT DP, a multi-base ALT, FORMAT GQ, a missing GT), for the port the filters of
`linkdatagen run` (FILTER, depth, GQ, REF differing from the annotation).

  uv run scripts/hg19_reader_compare.py --brlmm calls.brlmm --hapmap annotHapMap2U.txt \\
      --fields NA12891=f1.tsv.gz NA12892=f2.tsv.gz NA12878=f3.tsv.gz \\
      --ped ceu_trio.ped --vcf v1.vcf.gz v2.vcf.gz v3.vcf.gz --annot v2.tsv.gz --pop CEU \\
      --out report.md

`--fields` files are written by `bcftools query -f` with the columns in FIELD_COLUMNS.
The BRLMM columns follow `--fields`, in the order given (the idlist order).
"""

import argparse
import gzip
import sys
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
]
"""Columns of the per-sample table: `bcftools query -f` with
'%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t%INFO/MQ\\t%INFO/INDEL\\t[%GT\\t%DP\\t%GQ]\\n'."""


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


def number(text: str) -> float | None:
    """A numeric field, or None when the field is '.' or empty."""
    try:
        return float(text)
    except ValueError:
        return None


def r997_reason(
    rec: Record | None, min_mq: float = 10, min_dp: float = 10, min_gq: float = 20
) -> str:
    """Why `vcf2linkdatagen.pl -vc ug` skips a record, or '' when it keeps it.

    The tests are those of the Perl, in its order: an INDEL flag; MQ below the minimum,
    where a missing MQ reads as 0; FORMAT/DP missing or below the minimum; an ALT longer
    than one character; GQ below the minimum when present; a `./.` genotype.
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
    if rec.gt.startswith("."):
        return "missing GT"
    return ""


def port_reason(
    rec: Record | None, annot_ref: str, min_dp: float = 10, min_gq: float = 20
) -> str:
    """Why `linkdatagen run` has no call from a record, as far as the VCF shows.

    The tests are the documented call filters: FILTER must be PASS, '.' or RefCall,
    the depth and GQ must reach their minima, REF must equal the annotation's, and the
    GT must not be missing. A deletion spanning the site, a multi-allelic record and
    other causes are not seen here and fall to the caller's 'other'.
    """
    if rec is None:
        return "no record"
    if rec.filter not in ("PASS", ".", "RefCall"):
        return "FILTER"
    if rec.ref.upper() != annot_ref.upper():
        return "REF differs from annotation"
    dp = number(rec.dp)
    if dp is not None and dp < min_dp:
        return "depth below minimum"
    gq = number(rec.gq)
    if gq is not None and gq < min_gq:
        return "GQ below minimum"
    if rec.gt.startswith("."):
        return "missing GT"
    return ""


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


def compare(args: argparse.Namespace) -> None:
    """Join r997's BRLMM calls with the port's calls and write the report."""
    sys.path.insert(0, str(Path(__file__).parent))
    from oracle_vcf import called_markers

    from pylinkdatagen.run.pipeline import RunConfig

    samples = [spec.split("=", 1)[0] for spec in args.fields]
    fields = {
        s: read_fields(Path(spec.split("=", 1)[1]))
        for s, spec in zip(samples, args.fields, strict=True)
    }
    hapmap = pl.read_csv(
        args.hapmap, separator="\t", comment_prefix="#", infer_schema_length=0
    ).select(
        pl.col("Chrom").str.replace("^chr", "").alias("chrom"),
        pl.col("physical_position_build37").cast(pl.Int64).alias("pos"),
        pl.col("rs_name"),
        pl.col("A").alias("hm_a"),
        pl.col("B").alias("hm_b"),
    )
    brlmm = pl.read_csv(
        args.brlmm,
        separator="\t",
        has_header=False,
        infer_schema_length=0,
        new_columns=["rs_name", *samples],
    )
    config = RunConfig(
        ped=args.ped, vcfs=tuple(args.vcf), annotation=args.annot, pop=args.pop
    )
    called, calls, inputs = called_markers(config)
    port = called.frame.select(
        "chrom", "pos", "ref", "allele_a", "allele_b"
    ).with_columns(pl.col("pos").cast(pl.Int64))
    port_calls = {name: calls.calls[:, i] for i, name in enumerate(inputs.vcf_names)}

    both_sites = hapmap.join(port, on=["chrom", "pos"], how="inner")
    r997_calls = both_sites.join(brlmm, on="rs_name", how="left")
    port_index = {
        (c, p): i
        for i, (c, p) in enumerate(zip(port["chrom"], port["pos"], strict=True))
    }
    rows: list[dict[str, str]] = []
    for row in r997_calls.iter_rows(named=True):
        key = (row["chrom"], row["pos"])
        for sample in samples:
            code = row.get(sample)
            r_bases = (
                brlmm_bases(int(code), row["hm_a"], row["hm_b"])
                if code is not None and int(code) >= 0
                else None
            )
            p_bases = port_bases(
                int(port_calls[sample][port_index[key]]),
                row["allele_a"],
                row["allele_b"],
            )
            cls = agreement(r_bases, p_bases)
            rec = fields[sample].get(key)
            rows.append(
                {
                    "sample": sample,
                    "class": cls,
                    "r997": ""
                    if r_bases
                    else r997_reason(rec) or "kept by filters, not coded",
                    "port": "" if p_bases else port_reason(rec, row["ref"]) or "other",
                }
            )
    table = tabulate(rows)
    text = (
        "# r997 and port readers on the same VCFs\n\n"
        f"Sites in the HapMap II annotation: {hapmap.height:,}. Sites in the port's "
        f"annotation and called by the port for at least one sample: {port.height:,}. "
        f"Sites in both: {both_sites.height:,}.\n\n" + to_markdown(table)
    )
    Path(args.out).write_text(text)
    print(text)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--brlmm", type=Path, required=True)
    parser.add_argument("--hapmap", type=Path, required=True)
    parser.add_argument(
        "--fields", nargs="+", required=True, help="SAMPLE=table.tsv.gz"
    )
    parser.add_argument("--ped", type=Path, required=True)
    parser.add_argument("--vcf", type=Path, nargs="+", required=True)
    parser.add_argument("--annot", type=Path, required=True)
    parser.add_argument("--pop", default="CEU")
    parser.add_argument("--out", type=Path, required=True)
    compare(parser.parse_args())


if __name__ == "__main__":
    main()
