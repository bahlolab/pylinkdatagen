"""Illumina GenomeStudio FinalReport files.

Follows r997 `read_in_brlmm` for `-data i` (linkdatagen.pl L1680-1762, L1904-1937).
Calls are kept as allele pairs (`AG`, `--`) on the Top strand until `match` recodes
them against the annotation. Differences from r997: `-callDir` may be a directory or a
file-name prefix (bug 18), and samples must report the same set of SNPs (r997 compares
row counts only); `remove_ais` keeps the SNPs common to every sample.

`linkdatagen run` identifies samples by the `Sample ID` column instead, so a file can
hold several samples and file names do not matter there (see `parse_final_report`).
"""

import dataclasses
import os
import re
from collections.abc import Collection, Mapping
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
    indels: frozenset[str] = frozenset()
    """SNPs with an insertion or deletion call in this sample (left out of `calls`)."""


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


@dataclass
class ParsedFinalReport:
    """What one pass over a FinalReport gives: its samples, in file order, the calls
    of the wanted ones, and how its positions compare with a reference."""

    samples: dict[str, FinalReport]
    """Calls of each sample that was wanted."""
    names: tuple[str, ...]
    """Every sample in the file, wanted or not."""
    compared: int = 0
    """Rows of the file's first sample at a SNP of the reference, on its chromosome."""
    agreeing: int = 0
    """Of those, rows at the reference position."""
    skipped: set[str] = field(default_factory=set)
    """Names of rows left out because the name is neither `rs` and digits nor a marker
    of the reference."""


@dataclass
class _Calls:
    """The calls of one sample while its file is being read."""

    calls: dict[str, str] = field(default_factory=dict)
    indels: set[str] = field(default_factory=set)
    rows: int = 0
    hom: int = 0
    het: int = 0
    miss: int = 0

    def add(self, snp: str, a1: str, a2: str) -> bool:
        """Add one row; False when the SNP was already seen for this sample, as a
        call or an indel.

        As in r997, a call row replaces an earlier call, and an indel row after a call
        leaves the call in place. The run stops on any repeat, so it never uses that.
        """
        pair = a1 + a2
        repeated = snp in self.calls or snp in self.indels
        if "I" in pair or "D" in pair:
            self.indels.add(snp)
            return not repeated
        self.rows += 1
        self.miss += pair == "--"
        self.hom += a1 != "-" and a1 == a2
        self.het += a1 != a2
        self.calls[snp] = pair
        return not repeated

    def freeze(self) -> FinalReport:
        return FinalReport(
            self.calls, self.rows, self.hom, self.het, self.miss, frozenset(self.indels)
        )


def compare_position(
    parsed: ParsedFinalReport,
    reference: Mapping[str, tuple[str, int | None]],
    snp: str,
    fields: list[str],
    place: list[int],
) -> None:
    """Count one row in `parsed.compared`, and in `parsed.agreeing` when its position
    is the reference's, if the SNP is in `reference` on the same chromosome.

    `place` holds the `Chr` and `Position` column numbers.
    """
    known = reference.get(snp)
    if known is None or known[1] is None:
        return
    if len(fields) <= max(place) or not fields[place[1]].isdigit():
        return
    if fields[place[0]].removeprefix("chr") == known[0]:
        parsed.compared += 1
        parsed.agreeing += known[1] == int(fields[place[1]])


def parse_final_report(
    path: Path,
    wanted: Collection[str] | None = None,
    reference: Mapping[str, tuple[str, int | None]] | None = None,
    by_sample: bool = True,
    pass_through: Collection[str] | None = None,
) -> ParsedFinalReport:
    """Read a FinalReport once, keeping SNPs that are not insertions or deletions
    and are named like `rs123` or are in `pass_through`, for each sample in
    `wanted` (every sample if None).

    A file holds one or several samples, told apart by the `Sample ID` column
    wherever it is. A file without that column is one sample, named from the file
    name (`name_from_file`). With `by_sample` false, every row is one sample, as in
    r997. `reference` maps SNP names to chromosome and position; rows of the file's
    first sample are compared with it, when the file has `Chr` and `Position`.
    `pass_through` names the SNPs with other names to keep, such as the `GSA-rs123`
    or `1:103380393` probes of a Global Screening Array. It is the ids of a native
    version-2 annotation, and is None for a legacy one, which keeps r997's rule.
    """
    parsed = ParsedFinalReport({}, ())
    sample_default = name_from_file(path)
    accumulated: dict[str, _Calls] = {}
    names: dict[str, None] = {}
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("[Dat"):
                break
        else:
            if by_sample:
                raise InputError(f"{path}: no [Data] section; is this a FinalReport?")
        header_line = handle.readline().rstrip("\n")
        while by_sample and not header_line.strip():
            line = handle.readline()
            if not line:
                break
            header_line = line.rstrip("\n")
        if by_sample and header_line.strip() and "\t" not in header_line:
            raise InputError(
                f"{path}: the [Data] section is not tab-separated; export "
                "tab-separated text from GenomeStudio"
            )
        header = header_line.split("\t")
        missing = [c for c in (SNP_COLUMN, *ALLELE_COLUMNS) if c not in header]
        if by_sample and missing and header_line.strip():
            raise InputError(
                f"{path}: missing column(s) {', '.join(missing)}; export the "
                "Top-strand alleles (Allele1 - Top, Allele2 - Top) from GenomeStudio"
            )
        snp_col, a1_col, a2_col = column_indices(header)
        sample_col = header.index(SAMPLE_COLUMN) if SAMPLE_COLUMN in header else None
        place = [
            header.index(c) for c in (CHROM_COLUMN, POSITION_COLUMN) if c in header
        ]
        compare = reference is not None and len(place) == 2
        needed = max(snp_col, a1_col, a2_col)
        if by_sample and sample_col is not None:
            needed = max(needed, sample_col)
        first = None
        first_seen: str | None = None
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= needed:
                continue
            sample = (
                fields[sample_col]
                if by_sample and sample_col is not None
                else sample_default
            )
            names.setdefault(sample)
            first_seen = sample if first_seen is None else first_seen
            # A wanted sample is kept even when none of its rows are rs-like or annotation markers.
            kept = wanted is None or sample in wanted
            if kept:
                accumulated.setdefault(sample, _Calls())
            snp = fields[snp_col]
            if RS_ID.fullmatch(snp) is None and (
                pass_through is None or snp not in pass_through
            ):
                if sample == first_seen:
                    parsed.skipped.add(snp)
                continue
            first = sample if first is None else first
            if compare and reference is not None and sample == first:
                compare_position(parsed, reference, snp, fields, place)
            if kept:
                new = accumulated[sample].add(snp, fields[a1_col], fields[a2_col])
                if by_sample and not new:
                    raise InputError(
                        f"{path}: SNP {snp} appears more than once for sample "
                        f"{sample}; the file may hold several samples without a "
                        "Sample ID column"
                    )
    parsed.samples = {name: calls.freeze() for name, calls in accumulated.items()}
    parsed.names = tuple(names)
    return parsed


def read_final_report(path: Path) -> FinalReport:
    """Read one FinalReport as r997 does: every row is one sample's."""
    parsed = parse_final_report(path, by_sample=False)
    return next(iter(parsed.samples.values()), FinalReport({}, 0, 0, 0, 0))


def name_from_file(path: Path) -> str:
    """A sample's name from its FinalReport's file name, for a file with no `Sample ID`.

    The compression suffix and the extension go, and the `FinalReport` part becomes
    one separator, trimmed at the ends: `Proj_FinalReport_1.txt` gives `Proj_1` and
    `P1.FinalReport.txt` gives `P1`.
    """
    stem = COMPRESSION_SUFFIX.sub("", path.name)
    if Path(stem).suffix.lower() in FINAL_REPORT_SUFFIXES:
        stem = stem.rsplit(".", 1)[0]
    return FINAL_REPORT_NAME.sub("_", stem).strip("._-") or stem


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
    if spec.endswith(("/", os.sep)) and not path.is_dir():
        raise InputError(f"folder {spec} does not exist")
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
    drop_indels: bool = False,
) -> tuple[AlleleCalls, CallTallies]:
    """Merge per-sample reports into one SNP-by-sample matrix of allele pairs.

    `override_hint` ends the stop on differing SNP sets, for callers without
    `-removeAIS`. With `drop_indels`, a SNP with an insertion or deletion call in any
    sample is an indel everywhere, so a `--` at it in another sample does not make the
    SNP sets differ; r997 does not do this, and stops. The returned tallies are
    r997's: rows counted per file as read, before the SNPs that `drop_indels` drops
    and before `remove_ais` leaves out the SNPs that not every sample reports. The run
    does not use them.
    """
    if drop_indels:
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
        if drop_indels and not every:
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
