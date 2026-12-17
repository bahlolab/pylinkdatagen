"""Pedigree files and the mapping of pedigree rows to genotype samples.

Follows r997 `read_in_ped` (linkdatagen.pl L2054-2197) and the whichsamples readers
(L1598-1622), keeping r997's checks and messages. Differences: the header rule is
explicit unless `header="legacy"`, any line ending is accepted, a pedigree loop is an
error, CR is stripped from whichSamplesList entries, and checks run one at a time over
every row, where r997 runs all of them on each row in turn, so a pedigree with several
errors may report a different one first.
"""

import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import numpy as np
import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.compressed import read_text
from pylinkdatagen.model import Pedigree, SampleMap

COLUMNS = ("fid", "iid", "pid", "mid", "sex", "affection")
SEXES = frozenset({"0", "1", "2"})
"""Valid sex codes: unknown, male, female."""
HeaderRule = Literal["auto", "legacy", "yes", "no"]


def has_header(first_line: str, rule: HeaderRule = "auto") -> bool:
    """Whether the first pedigree line is a header.

    `auto` recognises a line starting with `#` or `FID`; `legacy` is r997's rule,
    which treats any first line without a digit as a header (bug 19).
    """
    match rule:
        case "yes":
            return True
        case "no":
            return False
        case "legacy":
            return re.search(r"\d", first_line) is None
        case "auto":
            stripped = first_line.lstrip()
            return stripped.startswith("#") or stripped.upper().startswith("FID")


def check_row(fields: list[str]) -> None:
    """Raise if a pedigree row lacks six fields or has an invalid sex code."""
    if len(fields) != 6:
        raise InputError(
            f"Error in pedigree file: A line has {len(fields)} entries instead of 6."
        )
    if fields[4] not in SEXES:
        raise InputError(
            "The 5th column of your pedfile should describe the sex of the "
            "individuals.\n\nIt can only take values 0 (unknown), 1 (male) or "
            f"2 (female). Invalid value identified: {fields[4]}"
        )


def check_not_blank(path: Path, lines: list[str]) -> None:
    """Raise if no pedigree line, after the header, has text."""
    if not any(line.strip() for line in lines):
        raise InputError(f"Pedigree file {path} holds no individual")


def read_pedigree(path: Path, header: HeaderRule = "auto") -> pl.DataFrame:
    """Read the six pedigree columns as strings, in file order."""
    lines = read_text(path).splitlines()
    if lines and has_header(lines[0], header):
        lines = lines[1:]
    check_not_blank(path, lines)
    rows = [line.split() for line in lines]
    for fields in rows:
        check_row(fields)
    return pl.DataFrame(rows, schema=dict.fromkeys(COLUMNS, pl.String), orient="row")


def check_parents(frame: pl.DataFrame) -> None:
    """Raise on r997's per-individual parent checks, first failure first."""
    for fid, iid, pid, mid, _, _ in frame.iter_rows():
        if (pid == "0") != (mid == "0"):
            raise InputError(
                "Individuals must have both or neither (0 0) parents defined: "
                f"{fid} {iid}'s father = {pid} and mother = {mid}"
            )
        if pid != "0" and pid == mid:
            raise InputError(
                "Individual's parents must be different: "
                f"{fid} {iid}'s father = {pid} and mother = {mid}"
            )
        if pid == iid:
            raise InputError(
                "Paternal ID (PID) must be different to individual ID (IID): "
                f"FID = {fid} IID = {iid} PID = {pid}"
            )
        if mid == iid:
            raise InputError(
                "Maternal ID (MID) must be different to individual ID (IID): "
                f"FID = {fid} IID = {iid} MID = {mid}"
            )


def check_duplicates(frame: pl.DataFrame) -> None:
    """Raise if any (FID, IID) appears twice."""
    duplicated = frame.filter(pl.struct("fid", "iid").is_duplicated())
    if duplicated.height:
        fid, iid = duplicated.row(0)[:2]
        raise InputError(
            "Duplicate individuals have been found in your pedfile: "
            f"FID = {fid} and IID = {iid}"
        )


def parent_indices(frame: pl.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Row index of each individual's father and mother (-1 for founders).

    Raises r997's errors for a parent missing from the family or of the wrong sex.
    """
    rows = {
        (fid, iid): i
        for i, (fid, iid) in enumerate(frame.select("fid", "iid").iter_rows())
    }
    sexes = frame["sex"].to_list()
    father = np.full(frame.height, -1, dtype=np.int64)
    mother = np.full(frame.height, -1, dtype=np.int64)
    for i, (fid, iid, pid, mid, _, _) in enumerate(frame.iter_rows()):
        if pid == "0":
            continue
        for parent, role, sex, label, out in (
            (pid, "father", "1", "male (1)", father),
            (mid, "mother", "2", "female (2)", mother),
        ):
            j = rows.get((fid, parent))
            if j is None:
                raise InputError(
                    f'Individual "{fid} {iid}" is described as having a {role} '
                    f'"{fid} {parent}" who can not be found in the pedigree file.'
                )
            if sexes[j] != sex:
                raise InputError(
                    f'Individual "{fid} {iid}" has a {role} "{fid} {parent}" whose '
                    f"sex must be labelled {label} in the pedfile: wrong value = {sexes[j]}"
                )
            out[i] = j
    return father, mother


def check_no_loops(father: np.ndarray, mother: np.ndarray, frame: pl.DataFrame) -> None:
    """Raise if anyone is their own ancestor."""
    parents = [
        [p for p in (f, m) if p >= 0] for f, m in zip(father, mother, strict=True)
    ]
    state = [0] * len(parents)  # 0 unvisited, 1 on the current path, 2 done

    def visit(i: int) -> None:
        state[i] = 1
        for p in parents[i]:
            if state[p] == 1:
                fid, iid = frame.row(i)[:2]
                raise InputError(
                    f'Individual "{fid} {iid}" is their own ancestor; '
                    "the pedigree contains a loop."
                )
            if state[p] == 0:
                visit(p)
        state[i] = 2

    for i in range(len(parents)):
        if state[i] == 0:
            visit(i)


def build_pedigree(frame: pl.DataFrame) -> Pedigree:
    """Validate pedigree rows and resolve parents."""
    check_parents(frame)
    check_duplicates(frame)
    father, mother = parent_indices(frame)
    check_no_loops(father, mother, frame)
    return Pedigree(frame=frame, father_idx=father, mother_idx=mother)


def read_which_samples_file(path: Path) -> SampleMap:
    """Read a whichSamplesFile: one line of genotype columns, 0 for ungenotyped."""
    lines = read_text(path).splitlines()
    tokens = lines[0].split() if lines else []
    try:
        columns = tuple(int(token) for token in tokens)
    except ValueError as err:
        raise InputError(
            f"whichSamplesFile {path} must contain integers: {err}"
        ) from err
    return SampleMap(columns=columns)


def read_which_samples_list(path: Path) -> SampleMap:
    """Read a whichSamplesList: one call file per pedigree row, 0 for ungenotyped."""
    entries = tuple(read_text(path).splitlines())
    columns = []
    n = 0
    for entry in entries:
        if entry == "0":
            columns.append(0)
        else:
            n += 1
            columns.append(n)
    return SampleMap(columns=tuple(columns), files=entries)


def check_sample_count(frame: pl.DataFrame, samples: SampleMap) -> None:
    """Raise if the pedigree and whichsamples input have different lengths."""
    if frame.height != len(samples.columns):
        raise InputError(
            "The number of lines in you whichsamples file and your pedigree file "
            f"differ: whichsamples file = {len(samples.columns)} "
            f"pedigree file = {frame.height}"
        )


def sample_ids(frame: pl.DataFrame, samples: SampleMap) -> tuple[tuple[str, str], ...]:
    """(FID, IID) of each genotyped individual, in pedigree order."""
    pairs = frame.select("fid", "iid").rows()
    return tuple(pairs[i] for i in samples.genotyped())


SAFE_STEM = re.compile(r"[A-Za-z0-9._-]+")


def check_output_stem(path: Path) -> None:
    """Stop before any MERLIN output if the file stem is unsafe in names and scripts.

    Only the MERLIN files and scripts use the stem. The scripts `rm` and `mv` files
    by name, so a space or a wildcard would change what those commands touch
    (divergence 62). The stem always follows `merlin_<part>_`, so a leading dash is
    harmless.
    """
    if not SAFE_STEM.fullmatch(path.stem):
        raise InputError(
            f"the pedigree file name {path.name!r} cannot be used: the MERLIN files and "
            "scripts are built from it, and it may hold only unaccented (ASCII) letters, "
            "digits, '.', '_' and '-'. Rename the file and run again"
        )


def output_stem(path: Path, r997: bool = False) -> str:
    """Name used in output files: the file stem.

    With `r997`, r997's text before the path's first dot (bug 13), for the oracle
    tests. The two agree for a bare file name with one dot.
    """
    if r997:
        return str(path).split(".")[0]
    return path.stem


@dataclass(frozen=True)
class SampleNames:
    """VCF sample names for pedigree individuals, by (FID, IID) or by IID alone."""

    by_id: Mapping[tuple[str, str], str] = field(default_factory=dict)
    by_iid: Mapping[str, str] = field(default_factory=dict)

    def name(self, fid: str, iid: str) -> str:
        """The VCF sample name of an individual: FID-qualified first, then IID."""
        return self.by_id.get((fid, iid), self.by_iid.get(iid, iid))


def read_sample_names(path: Path | None) -> SampleNames:
    """Read `IID name` or `FID IID name` lines (whitespace-separated)."""
    if path is None:
        return SampleNames()
    by_id: dict[tuple[str, str], str] = {}
    by_iid: dict[str, str] = {}
    for number, line in enumerate(read_text(path).splitlines(), start=1):
        match line.split():
            case []:
                continue
            case [iid, name]:
                duplicate = iid in by_iid
                by_iid[iid] = name
            case [fid, iid, name]:
                duplicate = (fid, iid) in by_id
                by_id[(fid, iid)] = name
            case _:
                raise InputError(
                    f"{path} line {number}: expected 'IID name' or 'FID IID name'"
                )
        if duplicate:
            raise InputError(f"{path} line {number}: individual listed twice")
    return SampleNames(by_id=by_id, by_iid=by_iid)
