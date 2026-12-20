"""Tests for the tabix and CSI index reader of the VCF reader."""

import shutil
import subprocess
from pathlib import Path

import pytest
from builders import markers_from

from pylinkdatagen.io.genotypes import vcf_index
from pylinkdatagen.io.genotypes.vcf import read_vcf
from pylinkdatagen.io.genotypes.vcf_index import (
    IndexContigs,
    bcf_contig_slots,
    read_index_contigs,
)

needs_bcftools = pytest.mark.skipif(
    shutil.which("bgzip") is None
    or shutil.which("tabix") is None
    or shutil.which("bcftools") is None,
    reason="bgzip, tabix and bcftools are needed to index a VCF or BCF",
)

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chrM,length=100000>\n"
    "##contig=<ID=chr1,length=100000>\n"
    "##contig=<ID=chr2,length=1000>\n"
    "##contig=<ID=chrX,length=100000>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)


def record(chrom: str, pos: int) -> str:
    return f"{chrom}\t{pos}\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n"


def indexed(tmp_path: Path, kind: str) -> Path:
    """A file with 3,000 chrM, 10,000 chr1, no chr2 and 2 chrX records, indexed."""
    plain = tmp_path / "plain.vcf"
    rows = [record("chrM", i) for i in range(1, 3001)]
    rows += [record("chr1", 7 * i) for i in range(1, 10001)]
    rows += [record("chrX", 5), record("chrX", 90000)]
    plain.write_text(HEADER + "".join(rows))
    if kind == "bcf":
        path = tmp_path / "S1.bcf"
        subprocess.run(
            ["bcftools", "view", "-Ob", "-o", str(path), str(plain)], check=True
        )
        subprocess.run(["bcftools", "index", "-f", str(path)], check=True)
        return Path(f"{path}.csi")
    path = tmp_path / "S1.vcf.gz"
    with path.open("wb") as out:
        subprocess.run(["bgzip", "-c", str(plain)], check=True, stdout=out)
    option = ["-C"] if kind == "csi" else []
    subprocess.run(["tabix", "-f", *option, "-p", "vcf", str(path)], check=True)
    return Path(f"{path}.{kind}")


@needs_bcftools
@pytest.mark.parametrize("kind", ["tbi", "csi"])
def test_a_vcf_index_gives_names_and_counts(tmp_path: Path, kind: str) -> None:
    # Arrange
    index = indexed(tmp_path, kind)

    # Act
    contigs = read_index_contigs(index)

    # Assert: the same numbers as `bcftools index -s`
    assert contigs == IndexContigs(["chrM", "chr1", "chrX"], [3000, 10000, 2])


@needs_bcftools
def test_a_bcf_index_gives_counts_in_header_order(tmp_path: Path) -> None:
    # Arrange
    index = indexed(tmp_path, "bcf")

    # Act
    contigs = read_index_contigs(index)

    # Assert: no names; chr2 has no bins, so no records
    assert contigs is not None
    assert contigs.names is None
    assert contigs.by_name(["chrM", "chr1", "chr2", "chrX"]) == {
        "chrM": 3000,
        "chr1": 10000,
        "chr2": 0,
        "chrX": 2,
    }


@pytest.mark.parametrize("content", [b"", b"not an index", b"\x1f\x8b\x08\x00"])
def test_an_unreadable_index_gives_none(tmp_path: Path, content: bytes) -> None:
    # Arrange
    index = tmp_path / "S1.vcf.gz.tbi"
    index.write_bytes(content)

    # Act
    contigs = read_index_contigs(index)

    # Assert
    assert contigs is None


def test_an_index_with_fewer_names_than_counts_gives_no_counts() -> None:
    # Arrange
    contigs = IndexContigs(["chr1"], [5, 7])

    # Act
    counts = contigs.by_name([])

    # Assert
    assert counts == {}


def gap_bcf(tmp_path: Path) -> Path:
    """A BCF whose contigs have IDX 0, 2 and 3, with records on IDX 0 and 2 only."""
    plain = tmp_path / "gap.vcf"
    plain.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chrM,length=1000,IDX=0>\n"
        "##contig=<ID=chr1,length=1000,IDX=2>\n"
        "##contig=<ID=chrX,length=1000,IDX=3>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        + record("chrM", 5)
        + record("chr1", 5)
        + record("chr1", 9)
    )
    path = tmp_path / "gap.bcf"
    subprocess.run(["bcftools", "view", "-Ob", "-o", str(path), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-f", str(path)], check=True)
    return path


@needs_bcftools
def test_bcf_contig_slots_follow_the_idx_values(tmp_path: Path) -> None:
    # Arrange
    path = gap_bcf(tmp_path)
    contigs = read_index_contigs(Path(f"{path}.csi"))

    # Act
    slots = bcf_contig_slots(path)

    # Assert: the counts land on their own names, across the gap; the index ends
    # at chr1, the last contig with records
    assert slots == ["chrM", None, "chr1", "chrX"]
    assert contigs is not None
    assert contigs.counts == [1, 0, 2]
    assert contigs.by_name(slots or []) == {"chrM": 1, "chr1": 2, "chrX": 0}


@needs_bcftools
def test_a_right_bcf_index_with_an_idx_gap_does_not_stop_the_run(
    tmp_path: Path,
) -> None:
    # Arrange
    path = gap_bcf(tmp_path)
    sites = markers_from(
        {
            "id": ["1:5:A:C"],
            "chrom": ["1"],
            "pos": [5],
            "ref": ["A"],
            "alt": ["C"],
            "allele_a": ["A"],
            "allele_b": ["C"],
        }
    )

    # Act
    _, report = read_vcf([path], sites, ["S1"], (("F", "S1"),))

    # Assert
    assert report.sites_called == 1


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("##contig=<ID=a>\n##contig=<ID=b>\n", ["a", "b"]),
        ("##contig=<ID=a,IDX=1>\n##contig=<ID=b,IDX=0>\n", ["b", "a"]),
        ("##contig=<ID=a,IDX=0>\n##contig=<ID=b>\n", None),
    ],
)
def test_bcf_contig_slots_need_idx_on_every_line_or_on_none(
    monkeypatch: pytest.MonkeyPatch, text: str, expected: list[str] | None
) -> None:
    # Arrange
    monkeypatch.setattr(vcf_index, "bcf_header_text", lambda _: text)

    # Act
    slots = vcf_index.bcf_contig_slots(Path("x.bcf"))

    # Assert
    assert slots == expected
