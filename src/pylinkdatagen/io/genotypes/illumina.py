"""Illumina GenomeStudio FinalReport files, one per sample.

Follows r997 `read_in_brlmm` for `-data i` (linkdatagen.pl L1680-1762, L1904-1937).
Calls are kept as allele pairs (`AG`, `--`) on the Top strand until `match` recodes
them against the annotation. Differences from r997: `-callDir` may be a directory or a
file-name prefix (bug 18), and samples must report the same set of SNPs (r997 compares
row counts only); `remove_ais` keeps the SNPs common to every sample.
"""

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.compressed import open_text
from pylinkdatagen.model import AlleleCalls, CallTallies, SampleMap

SNP_COLUMN = "SNP Name"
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
    rows = samples.genotyped()
    if samples.files is not None:
        return [final_report_path(call_dir, samples.files[i]) for i in rows]
    return [final_report_path(call_dir, samples.columns[i]) for i in rows]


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
    rows = hom = het = miss = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("[Dat"):
                break
        snp_col, a1_col, a2_col = column_indices(
            handle.readline().rstrip("\n").split("\t")
        )
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= max(snp_col, a1_col, a2_col):
                continue
            if RS_ID.fullmatch(fields[snp_col]) is None:
                continue
            a1, a2 = fields[a1_col], fields[a2_col]
            if "I" in a1 + a2 or "D" in a1 + a2:
                continue
            rows += 1
            miss += a1 + a2 == "--"
            hom += a1 != "-" and a1 == a2
            het += a1 != a2
            calls[fields[snp_col]] = a1 + a2
    return FinalReport(calls=calls, rows=rows, hom=hom, het=het, miss=miss)


def combine_final_reports(
    reports: list[FinalReport],
    sample_ids: tuple[tuple[str, str], ...],
    remove_ais: bool = False,
) -> tuple[AlleleCalls, CallTallies]:
    """Merge per-sample reports into one SNP-by-sample matrix of allele pairs."""
    common = set(reports[0].calls).intersection(*(r.calls for r in reports[1:]))
    every = dict.fromkeys(snp for r in reports for snp in r.calls)
    if len(common) != len(every):
        if not remove_ais:
            raise InputError(
                "Samples have different sets of SNPs. Check before proceeding, and "
                "consider using -removeAIS to override this issue."
            )
        every = {snp: None for snp in every if snp in common}
    ids = np.array(list(every), dtype=object)
    calls = np.array([[r.calls[snp] for r in reports] for snp in ids], dtype="<U2")
    tallies = CallTallies(
        hom=np.array([r.hom for r in reports]),
        het=np.array([r.het for r in reports]),
        miss=np.array([r.miss for r in reports]),
        total=np.array([r.rows for r in reports]),
    )
    return AlleleCalls(marker_ids=ids, sample_ids=sample_ids, calls=calls), tallies
