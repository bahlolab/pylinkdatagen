"""Illumina GenomeStudio FinalReport files.

Calls stay Top-strand allele pairs until `match` recodes them. Unlike r997, `-callDir`
may be a directory or a prefix (bug 18), and samples must report the same SNP set
(r997 compares row counts only).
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
from pylinkdatagen.resources.panel import BASES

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


def is_base_call(pair: str) -> bool:
    """True for a call of two bases (A, C, G or T); a blank or `--` call is not."""
    return len(pair) == 2 and all(base in BASES for base in pair)


@dataclass(frozen=True)
class FinalReport:
    """One sample's calls, by SNP, with r997's counts over the rows kept."""

    calls: dict[str, str]
    rows: int
    hom: int
    het: int
    miss: int
    indels: frozenset[str] = frozenset()  # left out of `calls`
    via_alias: int = 0
    """Markers whose call came from a row under an alias name."""
    alias_with_kept: int = 0
    """Markers reported under the kept name and under at least one alias."""
    alias_conflicts: int = 0
    """Markers whose kept-name call and alias call differ; the call is set missing."""


def final_report_path(call_dir: str, entry: str | int) -> Path:
    """A sample's FinalReport, inside `call_dir` if a directory, else after it as prefix."""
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
    """One pass over a FinalReport: wanted samples' calls and a position comparison."""

    samples: dict[str, FinalReport]
    names: tuple[str, ...]  # every sample in the file, wanted or not
    # Rows of the first sample at a reference SNP on its chromosome, and of those,
    # rows at the reference position.
    compared: int = 0
    agreeing: int = 0
    skipped: set[str] = field(default_factory=set)  # names neither rs-like nor passed


@dataclass
class _Calls:
    calls: dict[str, str] = field(default_factory=dict)
    indels: set[str] = field(default_factory=set)
    rows: int = 0
    hom: int = 0
    het: int = 0
    miss: int = 0
    alias_rows: dict[str, list[tuple[str, str]]] = field(default_factory=dict)
    via_alias: int = 0
    alias_with_kept: int = 0
    alias_conflicts: int = 0

    def add_alias(self, marker: str, a1: str, a2: str) -> None:
        """Hold a row named by an alias of `marker` until the whole sample is read."""
        self.alias_rows.setdefault(marker, []).append((a1, a2))

    def replace_call(self, snp: str, a1: str, a2: str) -> None:
        """Replace the call of `snp` by `a1 a2`, moving its hom, het and miss tallies."""
        old = self.calls[snp]
        first, second = old[:1], old[1:]
        self.miss -= old == "--"
        self.hom -= first != "-" and first == second
        self.het -= first != second
        self.calls[snp] = a1 + a2
        self.miss += a1 + a2 == "--"
        self.hom += a1 != "-" and a1 == a2
        self.het += a1 != a2

    def resolve_aliases(self) -> None:
        """Give each marker the call of its kept name, else of its alias.

        A no-call (anything that is not two bases) under one name gives way to a
        real call under another. Two real calls with different alleles are a
        conflict, and the call is set missing. The counters are per marker.
        """
        for marker, rows in self.alias_rows.items():
            if marker in self.indels:
                continue
            had_kept = marker in self.calls
            current = self.calls.get(marker)
            from_alias = conflicted = False
            for a1, a2 in rows:
                pair = a1 + a2
                if "I" in pair or "D" in pair:
                    self.add(marker, a1, a2)
                    break
                if current is None:
                    self.add(marker, a1, a2)
                    current, from_alias = pair, True
                elif conflicted or not is_base_call(pair):
                    continue
                elif not is_base_call(current):
                    self.replace_call(marker, a1, a2)
                    current, from_alias = pair, True
                elif "".join(sorted(pair)) != "".join(sorted(current)):
                    self.replace_call(marker, "-", "-")
                    current, conflicted = "--", True
            self.via_alias += from_alias
            self.alias_with_kept += had_kept
            self.alias_conflicts += conflicted

    def add(self, snp: str, a1: str, a2: str) -> bool:
        """Add one row. False when the SNP was already seen (call or indel)."""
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
        self.resolve_aliases()
        return FinalReport(
            self.calls,
            self.rows,
            self.hom,
            self.het,
            self.miss,
            frozenset(self.indels),
            self.via_alias,
            self.alias_with_kept,
            self.alias_conflicts,
        )


def compare_position(
    parsed: ParsedFinalReport,
    reference: Mapping[str, tuple[str, int | None]],
    snp: str,
    fields: list[str],
    place: list[int],
) -> None:
    """Count one row in `compared` and `agreeing`. `place` is the Chr and Position columns."""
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
    aliases: Mapping[str, str] | None = None,
) -> ParsedFinalReport:
    """Read a FinalReport once, keeping non-indel SNPs named `rs123` or in `pass_through`.

    Samples are told apart by `Sample ID` (else one sample named from the file).
    `pass_through` (version-2 annotation IDs, None for legacy) keeps e.g. GSA probes.
    `aliases` maps other probe names to the marker they stand for; a row under an alias
    name counts as a row of that marker (the names must also be in `pass_through`).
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
            # A wanted sample is kept even when none of its rows are kept.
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
            marker = aliases.get(snp) if aliases else None
            if compare and reference is not None and sample == first:
                compare_position(parsed, reference, marker or snp, fields, place)
            if kept and marker is not None:
                accumulated[sample].add_alias(marker, fields[a1_col], fields[a2_col])
            elif kept:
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
    """A sample name from the file name: `Proj_FinalReport_1.txt` gives `Proj_1`."""
    stem = COMPRESSION_SUFFIX.sub("", path.name)
    if Path(stem).suffix.lower() in FINAL_REPORT_SUFFIXES:
        stem = stem.rsplit(".", 1)[0]
    return FINAL_REPORT_NAME.sub("_", stem).strip("._-") or stem


def find_final_reports(spec: str) -> list[Path]:
    """FinalReport files named by a folder, a file, or a file-name prefix, sorted."""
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

    With `drop_indels` (unlike r997), an indel in any sample drops the SNP everywhere.
    Tallies are r997's, counted per file before any SNP is dropped.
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
