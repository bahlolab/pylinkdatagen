"""Builders for small synthetic inputs shared by the unit tests."""

from collections.abc import Sequence

import polars as pl

from pylinkdatagen.model import AnnotationFormat, Markers


def markers_from(
    columns: dict[str, list],
    fmt: AnnotationFormat = AnnotationFormat.LINKDATAGEN,
    freq_allele: str = "B",
) -> Markers:
    """Markers over a frame built from `columns`."""
    return Markers(frame=pl.DataFrame(columns), format=fmt, freq_allele=freq_allele)


def vcf_header(
    samples: Sequence[str],
    contigs: Sequence[tuple[str, int]] = (("chr1", 1000), ("chrX", 1000)),
    extra: Sequence[str] = (),
) -> str:
    """A VCF 4.2 header declaring GT, DP and GQ, ending with the column line."""
    lines = [
        "##fileformat=VCFv4.2",
        *(f"##contig=<ID={name},length={length}>" for name, length in contigs),
        *extra,
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">',
        "\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
            + list(samples)
        ),
    ]
    return "\n".join(lines) + "\n"
