"""Illumina GenomeStudio FinalReport files, one per sample.

Follows r997 `read_in_brlmm` for `-data i` (linkdatagen.pl L1680-1762, L1904-1937).
Calls are kept as allele pairs (`AG`, `--`) on the Top strand until `match` recodes
them against the annotation. Differences from r997: `-callDir` may be a directory or a
file-name prefix (bug 18), and samples must report the same set of SNPs (r997 compares
row counts only); `remove_ais` keeps the SNPs common to every sample.

`linkdatagen run` identifies a sample by the `Sample ID` inside its file instead (see
`find_final_reports` and `final_report_sample`), so file names do not matter there.
"""

import dataclasses
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.compressed import open_text
from pylinkdatagen.model import AlleleCalls, CallTallies, SampleMap

SNP_COLUMN = "SNP Name"
SAMPLE_COLUMN = "Sample ID"
CHROM_COLUMN = "Chr"
POSITION_COLUMN = "Position"
SAMPLE_SCAN_ROWS = 1_000_000
"""Data rows read to look for a second sample in a FinalReport (a chip of up to a
million SNPs lists every SNP of the first sample before the second)."""
FINAL_REPORT_SUFFIXES = (".txt", ".tsv", ".gz", ".bz2")
COMPRESSION_SUFFIX = re.compile(r"\.(gz|bz2)$", re.IGNORECASE)
FINAL_REPORT_WORD = re.compile(r"final_?report", re.IGNORECASE)
FINAL_REPORT_NAME = re.compile(r"[._-]*final_?report[._-]*", re.IGNORECASE)
ALLELE_COLUMNS = ("Allele1 - Top", "Allele2 - Top")
FALLBACK_COLUMNS = (1, 3, 4)
RS_ID = re.compile(r"rs\d+")


@dataclass(frozen=True)
class FinalReport:
    """One sample's calls, by SNP, with r997's counts over the rows kept."""

    calls: dict[str, str]
    rows: int
    hom: int
    het: int
    miss: int
    sample_ids: frozenset[str] = frozenset()
    """Distinct values of the `Sample ID` column; empty when the file has none."""
    indels: frozenset[str] = frozenset()
    """SNPs with an insertion or deletion call in this sample (left out of `calls`)."""
    positions: dict[str, tuple[str, int]] = field(default_factory=dict)
    """Chromosome and position of each kept SNP, when the file has `Chr` and
    `Position` columns."""


def final_report_path(call_dir: str, entry: str | int) -> Path:
    """A sample's FinalReport: a file named in a whichSamplesList, or r997's
    `_FinalReport<n>.txt` for a whichSamplesFile column number, inside `call_dir`
    if it is a directory and after it as a prefix otherwise."""
    name = f"_FinalReport{entry}.txt" if isinstance(entry, int) else entry
    if Path(call_dir).is_dir():
        return Path(call_dir) / name
    return Path(call_dir + name)


def final_report_paths(call_dir: str, samples: SampleMap) -> list[Path]:
    """FinalReport paths of the genotyped samples, in pedigree order."""
    entries = samples.files if samples.files is not None else samples.columns
    return [final_report_path(call_dir, entries[i]) for i in samples.genotyped()]


def column_indices(header: list[str]) -> tuple[int, int, int]:
    """Columns of SNP name and the two Top alleles; r997's fixed fallback if absent."""
    names = (SNP_COLUMN, *ALLELE_COLUMNS)
    if all(name in header for name in names):
        snp, a1, a2 = (header.index(name) for name in names)
        return snp, a1, a2
    return FALLBACK_COLUMNS


def read_final_report(path: Path) -> FinalReport:
    """Read one FinalReport, keeping rs-named SNPs that are not insertions/deletions."""
    calls: dict[str, str] = {}
    sample_ids: set[str] = set()
    indels: set[str] = set()
    positions: dict[str, tuple[str, int]] = {}
    rows = hom = het = miss = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("[Dat"):
                break
        header = handle.readline().rstrip("\n").split("\t")
        snp_col, a1_col, a2_col = column_indices(header)
        sample_col = header.index(SAMPLE_COLUMN) if SAMPLE_COLUMN in header else None
        place = [
            header.index(c) for c in (CHROM_COLUMN, POSITION_COLUMN) if c in header
        ]
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= max(snp_col, a1_col, a2_col):
                continue
            if sample_col is not None and sample_col < len(fields):
                sample_ids.add(fields[sample_col])
            if RS_ID.fullmatch(fields[snp_col]) is None:
                continue
            a1, a2 = fields[a1_col], fields[a2_col]
            pair = a1 + a2
            if "I" in pair or "D" in pair:
                indels.add(fields[snp_col])
                continue
            if (
                len(place) == 2
                and len(fields) > max(place)
                and fields[place[1]].isdigit()
            ):
                positions[fields[snp_col]] = (fields[place[0]], int(fields[place[1]]))
            rows += 1
            miss += pair == "--"
            hom += a1 != "-" and a1 == a2
            het += a1 != a2
            calls[fields[snp_col]] = pair
    return FinalReport(
        calls=calls,
        rows=rows,
        hom=hom,
        het=het,
        miss=miss,
        sample_ids=frozenset(sample_ids),
        indels=frozenset(indels),
        positions=positions,
    )


def peek_final_report(path: Path) -> tuple[list[str], list[str]]:
    """The column names of a FinalReport's data section and its first data row.

    The row is empty when the section has no data.
    """
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("[Dat"):
                break
        else:
            raise InputError(f"{path}: no [Data] section; is this a FinalReport?")
        header = handle.readline().rstrip("\n").split("\t")
        first: list[str] = []
        needed = max(column_indices(header))
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) > needed:
                first = fields
                break
    return header, first


def name_from_file(path: Path) -> str:
    """A FinalReport's file name without the compression suffix, the extension and
    the `FinalReport` part."""
    stem = COMPRESSION_SUFFIX.sub("", path.name).rsplit(".", 1)[0]
    return FINAL_REPORT_NAME.sub("", stem) or stem


def final_report_sample(path: Path) -> str:
    """The sample a FinalReport holds: the `Sample ID` of its first row, else its
    file name without the extension and the `FinalReport` part."""
    header, first = peek_final_report(path)
    if SAMPLE_COLUMN in header and header.index(SAMPLE_COLUMN) < len(first):
        return first[header.index(SAMPLE_COLUMN)]
    return name_from_file(path)


def leading_sample_ids(path: Path, limit: int = SAMPLE_SCAN_ROWS) -> frozenset[str]:
    """The `Sample ID` values in the first `limit` data rows, up to two of them.

    A FinalReport with calls for several samples lists them one after the other, so
    a second ID shows within the first SNPs' worth of rows. Empty when the file has
    no `Sample ID` column.
    """
    found: set[str] = set()
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("[Dat"):
                break
        header = handle.readline().rstrip("\n").split("\t")
        if SAMPLE_COLUMN not in header:
            return frozenset()
        column = header.index(SAMPLE_COLUMN)
        for row, line in enumerate(handle):
            if row >= limit:
                break
            fields = line.split("\t", column + 1)
            if len(fields) > column + 1:
                found.add(fields[column])
                if len(found) > 1:
                    break
    return frozenset(found)


def find_final_reports(spec: str) -> list[Path]:
    """FinalReport files named by a folder, a file, or a file-name prefix.

    A folder gives its files whose names contain `FinalReport`; a prefix, such as
    `batch1/run3_`, gives the files in its folder that start with it and contain
    `FinalReport`. Both are sorted by name and leave out hidden files and files
    with extensions other than `.txt`, `.tsv`, `.gz` and `.bz2` (in any case).
    """
    path = Path(spec)
    if path.is_file():
        return [path]
    folder, prefix = (path, "") if path.is_dir() else (path.parent, path.name)
    found = sorted(
        p
        for p in folder.glob("*")
        if p.is_file()
        and p.name.startswith(prefix)
        and not p.name.startswith(".")
        and FINAL_REPORT_WORD.search(p.name)
        and p.suffix.lower() in FINAL_REPORT_SUFFIXES
    )
    if not found:
        raise InputError(
            f"no FinalReport files found at {spec}; give a folder, a file or a "
            "file-name prefix, for files whose names contain 'FinalReport'"
        )
    return found


def combine_final_reports(
    reports: list[FinalReport],
    sample_ids: tuple[tuple[str, str], ...],
    remove_ais: bool = False,
    override_hint: str = ", and consider using -removeAIS to override this issue",
) -> tuple[AlleleCalls, CallTallies]:
    """Merge per-sample reports into one SNP-by-sample matrix of allele pairs.

    `override_hint` ends the stop on differing SNP sets, for callers without
    `-removeAIS`. The returned tallies are r997's: rows counted per file as read,
    before the SNPs that an indel in another sample drops, and before `remove_ais`
    leaves out the SNPs that not every sample reports. The run does not use them.
    """
    # A SNP with an insertion or deletion call in any sample is an indel everywhere,
    # so a `--` at it in another sample does not make the SNP sets differ.
    indels = frozenset().union(*(r.indels for r in reports))
    reports = [
        dataclasses.replace(
            r, calls={s: c for s, c in r.calls.items() if s not in indels}
        )
        for r in reports
    ]
    common = set(reports[0].calls).intersection(*(r.calls for r in reports[1:]))
    every = dict.fromkeys(snp for r in reports for snp in r.calls)
    if len(common) != len(every):
        if not remove_ais:
            raise InputError(
                f"Samples have different sets of SNPs. Check before proceeding"
                f"{override_hint}."
            )
        every = {snp: None for snp in every if snp in common}
        if not every:
            raise InputError("no SNP is reported by every sample")
    ids = pl.Series("id", list(every), dtype=pl.String)
    calls = np.array([[r.calls[snp] for r in reports] for snp in every], dtype="<U2")
    tallies = CallTallies(
        hom=np.array([r.hom for r in reports]),
        het=np.array([r.het for r in reports]),
        miss=np.array([r.miss for r in reports]),
        total=np.array([r.rows for r in reports]),
    )
    return AlleleCalls(marker_ids=ids, sample_ids=sample_ids, calls=calls), tallies
