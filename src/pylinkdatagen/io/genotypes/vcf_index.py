"""Read the contig names and the record counts of a tabix or CSI index.

htslib writes a pseudo-bin for each contig of an index, with two chunks: the file
offsets of the contig's first and last record, then the number of records on the
contig (mapped) and a second count (unmapped, always 0 for a VCF). `bcftools index
--nrecords` reads the same numbers. The layout is in the SAM/BAM specification
(sections 5.2 and 5.3) at https://samtools.github.io/hts-specs/. Hand-written to avoid
pysam.
"""

import gzip
import struct
from dataclasses import dataclass
from pathlib import Path

TBI_MAGIC = b"TBI\x01"
CSI_MAGIC = b"CSI\x01"
TBI_PSEUDO_BIN = 37450
TABIX_FIELDS = 28  # format, col_seq, col_beg, col_end, meta, skip, l_nm


@dataclass(frozen=True)
class IndexContigs:
    """What an index says about each contig, by name or by header position."""

    names: list[str] | None
    """Contig names in index order (tabix and CSI of a bgzipped VCF), else None."""
    counts: list[int | None]
    """Records on each contig in index order; None where the index has no count."""

    def by_name(self, header_contigs: list[str]) -> dict[str, int | None]:
        """Count by contig name, or no counts when the names cannot be matched.

        A BCF index has no names. It holds one count for each contig ID of the
        header, from 0 to the highest IDX. `header_contigs` (cyvcf2's `seqnames`)
        leaves out IDs with no contig line, so its order is the index order only
        when the two have the same length. An index whose names and counts differ in
        number is not one that htslib wrote, so it gets no counts either.
        """
        names = self.names if self.names is not None else header_contigs
        if len(names) != len(self.counts):
            return {}
        return dict(zip(names, self.counts, strict=True))


class Reader:
    """Little-endian fields from a decompressed index."""

    def __init__(self, data: bytes) -> None:
        self.data, self.at = data, 0

    def take(self, fmt: str) -> tuple:
        values = struct.unpack_from(f"<{fmt}", self.data, self.at)
        self.at += struct.calcsize(f"<{fmt}")
        return values

    def skip(self, size: int) -> None:
        self.at += size

    def names(self) -> list[str]:
        (length,) = self.take("i")
        raw = self.data[self.at : self.at + length]
        self.skip(length)
        return [name for name in raw.decode().split("\0") if name]


def contig_count(reader: Reader, pseudo_bin: int, has_loffset: bool) -> int | None:
    """Read one contig's bins and return the record count of its pseudo-bin."""
    (n_bin,) = reader.take("i")
    count = 0 if n_bin == 0 else None  # a contig with no bins has no records
    for _ in range(n_bin):
        (bin_id,) = reader.take("I")
        if has_loffset:
            reader.skip(8)
        (n_chunk,) = reader.take("i")
        if bin_id == pseudo_bin and n_chunk == 2:
            reader.skip(16)
            (count, _unmapped) = reader.take("QQ")
        else:
            reader.skip(16 * n_chunk)
    if not has_loffset:
        (n_intv,) = reader.take("i")
        reader.skip(8 * n_intv)
    return count


def tbi_contigs(reader: Reader) -> IndexContigs:
    (n_ref,) = reader.take("i")
    reader.skip(TABIX_FIELDS - 4)
    names = reader.names()
    counts = [contig_count(reader, TBI_PSEUDO_BIN, False) for _ in range(n_ref)]
    return IndexContigs(names, counts)


def csi_contigs(reader: Reader) -> IndexContigs:
    _min_shift, depth, l_aux = reader.take("iii")
    names = None
    if l_aux >= TABIX_FIELDS:
        start = reader.at
        reader.skip(TABIX_FIELDS - 4)
        names = reader.names()
        reader.at = start + l_aux
    else:
        reader.skip(l_aux)
    (n_ref,) = reader.take("i")
    pseudo_bin = ((1 << ((depth + 1) * 3)) - 1) // 7 + 1
    counts = [contig_count(reader, pseudo_bin, True) for _ in range(n_ref)]
    return IndexContigs(names, counts)


def read_index_contigs(index: Path) -> IndexContigs | None:
    """The contigs of a tabix or CSI index, or None when it cannot be read."""
    try:
        with gzip.open(index, "rb") as handle:
            reader = Reader(handle.read())
        magic = reader.data[:4]
        reader.skip(4)
        if magic == TBI_MAGIC:
            return tbi_contigs(reader)
        if magic == CSI_MAGIC:
            return csi_contigs(reader)
    except (OSError, EOFError, ValueError, struct.error, UnicodeDecodeError):
        return None
    return None
