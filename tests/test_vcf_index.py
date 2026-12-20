"""Tests for the tabix and CSI index reader of the VCF reader."""

import shutil
import subprocess
from pathlib import Path

import pytest

from pylinkdatagen.io.genotypes.vcf_index import IndexContigs, read_index_contigs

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


@needs_bcftools
def test_a_bcf_index_with_a_gap_in_the_contig_ids_gives_no_counts(
    tmp_path: Path,
) -> None:
    # Arrange: contig IDX 0 and 2, so the index has three slots and two names
    plain = tmp_path / "gap.vcf"
    plain.write_text(
        HEADER.replace(
            "##contig=<ID=chrM,length=100000>\n",
            "##contig=<ID=chrM,length=100000,IDX=0>\n",
        )
        .replace("##contig=<ID=chr1,length=100000>\n", "")
        .replace("##contig=<ID=chr2,length=1000>\n", "")
        .replace(
            "##contig=<ID=chrX,length=100000>\n",
            "##contig=<ID=chrX,length=100000,IDX=2>\n",
        )
        + record("chrM", 5)
        + record("chrX", 5)
        + record("chrX", 9)
    )
    path = tmp_path / "gap.bcf"
    subprocess.run(["bcftools", "view", "-Ob", "-o", str(path), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-f", str(path)], check=True)

    # Act
    contigs = read_index_contigs(Path(f"{path}.csi"))

    # Assert
    assert contigs is not None
    assert contigs.counts == [1, 0, 2]
    assert contigs.by_name(["chrM", "chrX"]) == {}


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
