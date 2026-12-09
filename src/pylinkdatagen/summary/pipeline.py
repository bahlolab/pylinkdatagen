"""The redacted summary of a finished `linkdatagen run` folder, as sections of text.

Everything here is built from counts, numbers and a fixed set of words. Text from a
run folder is mapped to one of those words (`choice`), with one exception: the
population names are copied if they are plain words (`copied`) and are then checked
by `summary.guard`. Individuals appear only as the labels of `summary.labels`, and
model names from MERLIN as `model<n>`. Family IDs, individual IDs, VCF sample names,
marker names and paths are read only to join tables and to test the result; they are
never written.
"""

import csv
import json
import re
from collections.abc import Collection, Sequence
from dataclasses import dataclass
from pathlib import Path

from pylinkdatagen.errors import InputError
from pylinkdatagen.model import HAPMAP_POPULATIONS
from pylinkdatagen.options import MendelAction, SexCheckPolicy, WfhbsMode
from pylinkdatagen.relatedness import (
    DEGREE_LABELS,
    FULL_SIBLINGS,
    NOT_CLASSIFIED,
    PARENT_OFFSPRING,
    UNRELATED,
)
from pylinkdatagen.summary import guard, lod
from pylinkdatagen.summary.labels import Individual, PedigreeRow, label_individuals

Row = tuple[str, ...]
Key = tuple[str, str]

PLAIN_WORD = re.compile(r"[A-Za-z0-9_.+\-]{1,40}")
TOOL = re.compile(r"linkdatagen \d+(\.\d+)*((a|b|rc)\d+)?(\.post\d+)?(\.dev\d+)?")
"""`linkdatagen ` and a public PEP 440 version, and nothing after it.

A local version segment (`+...`) is free text, so a version with one is written as
`unknown`."""
NUMBER = re.compile(r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?")
POPULATION_CODES = (
    *HAPMAP_POPULATIONS,
    "ALL", "AFR", "AMR", "EAS", "EUR", "SAS",
    "ACB", "BEB", "CDX", "CHS", "CLM", "ESN", "FIN", "GBR", "GWD", "IBS", "ITU",
    "KHV", "MSL", "MXL", "PEL", "PJL", "PUR", "STU", "YRI",
)  # fmt: skip
"""Population names accepted as reference text rather than run text.

These are the HapMap codes of the legacy annotations, the 1000 Genomes populations
and its superpopulations. Any other name, even one in the annotation header, is
copied and guarded, because `annot build` takes the names from the columns of the
sites table that the user gives it."""
CHROMOSOMES = {*(str(n) for n in range(1, 24)), "X"}

BUILDS = ("GRCh37", "GRCh38", "hg19", "hg38", "T2T-CHM13", "CHM13")
POLICIES = tuple(SexCheckPolicy)
MENDEL_ACTIONS = tuple(MendelAction)
WFHBS_MODES = tuple(WfhbsMode)
SEX_WORDS = ("male", "female", "unknown", "na", "ambiguous")
RELATIONSHIPS = (
    *DEGREE_LABELS,
    UNRELATED,
    PARENT_OFFSPRING,
    FULL_SIBLINGS,
    NOT_CLASSIFIED,
)
"""The words of the relatedness table, from `pylinkdatagen.relatedness`."""

MENDEL_CHECKS = (
    ("autosome and chromosome X", "autosome and X"),
    ("autosome", "autosome"),
    ("chromosome X only", "X only"),
    ("no SNPs for chromosome X", "none, no X calls"),
    ("individual not genotyped", "none, not genotyped"),
    ("without parents genotyped", "none, no genotyped parent"),
)
"""Start of a `Checks_Conducted` text and the word the summary gives it."""

VCF_COUNTS = (
    "records",
    "failed_filter",
    "ref_mismatch",
    "indel_records",
    "other_allele_records",
    "other_allele_calls",
    "deletion_records",
    "deleted_calls",
    "sites_called",
    "block_sites",
    "failed_calls",
    "imputed_ref",
)
MARKER_COUNTS = (
    "pseudoautosomal_dropped",
    "called",
    "after_mendel",
    "after_wfhbs",
    "selected",
)
FILTER_SETTINGS = ("min_dp", "min_gq", "pass_only", "max_ref_mismatch")
UNKNOWN_NOT_GENOTYPED = "recorded sex is unknown (not genotyped)"
"""The flag text of an individual with unknown sex who was not genotyped."""

MENDEL_COLUMNS = ("FID", "IID", "ME_Freq", "ME_Rate", "Checks_Conducted")
CALL_COLUMNS = ("FID", "IID", "CalRate", "Hom", "Het", "Miss")
SEX_COLUMNS = (
    "FID", "IID", "Sex", "InferredSex", "HetRatioX", "XCalls", "AutoCalls", "Flag",
)  # fmt: skip
RELATEDNESS_COLUMNS = (
    "FID1", "IID1", "FID2", "IID2", "Flagged", "Expected", "Observed",
    "ExpectedKinship", "ObservedKinship", "IBS0", "Markers",
)  # fmt: skip
POPULATION_COLUMNS = (
    "rank", "population", "mean_log_likelihood", "gap", "gap_se", "correlation",
    "chosen", "status",
)  # fmt: skip
COUNT_COLUMNS = ("Chr", "#_SNPs")
ERROR_COLUMNS = ("Chr", "ME_Freq")
SELECTED_COLUMNS = ("Chr", "#_SNPs", "Average_Heterozygosity")
"""The columns of each run table that the summary reads."""


@dataclass(frozen=True)
class Section:
    """A named table: a header and rows of text."""

    name: str
    header: Row
    rows: Sequence[Row]
    note: str = ""


@dataclass(frozen=True)
class RedactedSummary:
    """The sections of a summary, in the order they are written."""

    sections: list[Section]


def copied(value: object, fallback: str = "redacted") -> str:
    """`value` as a cell the guard checks, if it is a plain word; else a marker."""
    if value is None:
        return "NA"
    text = str(value)
    return guard.Copied(text) if PLAIN_WORD.fullmatch(text) else fallback


def known_populations(run_json: dict) -> frozenset[str]:
    """The population names that are reference text rather than run text.

    These are the names in the fixed list `POPULATION_CODES` that are also among the
    annotation's own populations (its `##populations` header as recorded in
    run.json). If run.json does not record them, the whole fixed list applies.
    """
    codes = frozenset(POPULATION_CODES)
    listed = lookup(run_json, "annotation.populations")
    if isinstance(listed, str) and listed:
        return codes & frozenset(listed.split(","))
    return codes


def population_cell(value: object, known: Collection[str]) -> str:
    """A population name: kept as it is when `known`, else copied and guarded.

    A known name comes from the annotation, not from the run's own text, so it may
    equal a short family or individual ID without leaking it.
    """
    text = str(value)
    if text in known and PLAIN_WORD.fullmatch(text):
        return text
    return copied(value)


def choice(value: object, allowed: Collection[str], fallback: str = "other") -> str:
    """`value` if it is one of the fixed words in `allowed`, else `fallback`."""
    text = str(value)
    return text if text in allowed else fallback


def number(value: object) -> str:
    """A count or a measurement as text; `NA` for anything else."""
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int | float):
        return str(value)
    if isinstance(value, str) and NUMBER.fullmatch(value.strip()):
        return value.strip()
    return "NA"


def cell_number(text: str) -> str:
    """A table cell that should be a number, `NA` when it is not."""
    text = text.strip()
    return text if NUMBER.fullmatch(text) else "NA"


def read_table(path: Path, required: Sequence[str] = ()) -> list[dict[str, str]]:
    """The rows of a tab-separated run table, keyed by its header names.

    An error if the file is missing or its header lacks a `required` column, which
    happens with a table from an older version.
    """
    if not path.is_file():
        raise InputError(f"{path.name} is not in the run folder; was the run finished?")
    with path.open(newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    if not rows:
        return []
    header = rows[0]
    for name in required:
        if name not in header:
            raise InputError(
                f"{path.name} has no column {name}; was it written by an older "
                "version of this tool?"
            )
    body = [cells for cells in rows[1:] if cells]
    if any(len(cells) < len(header) for cells in body):
        raise InputError(
            f"{path.name} has a row with fewer cells than its header; "
            "is the file damaged?"
        )
    return [dict(zip(header, cells, strict=False)) for cells in body]


def read_pedigree_rows(run_dir: Path) -> list[PedigreeRow]:
    """The individuals of `pedigree.txt`, in file order."""
    columns = ("FID", "IID", "PID", "MID", "Sex", "AffStat", "Genotyped?")
    rows = [
        PedigreeRow(
            fid=row["FID"],
            iid=row["IID"],
            pid=row["PID"],
            mid=row["MID"],
            sex=row["Sex"],
            affected=row["AffStat"],
            genotyped=row["Genotyped?"] == "Yes",
        )
        for row in read_table(run_dir / "pedigree.txt", columns)
        if all(name in row for name in columns)
    ]
    if not rows:
        raise InputError("pedigree.txt has no individuals")
    return rows


def read_run_json(run_dir: Path) -> dict:
    """`run.json`, which is read for counts and settings and to know what to hide."""
    path = run_dir / "run.json"
    if not path.is_file():
        raise InputError("run.json is not in the run folder; was the run finished?")
    try:
        record = json.loads(path.read_text())
    except (json.JSONDecodeError, UnicodeDecodeError):
        raise InputError("run.json is damaged: it is not valid JSON") from None
    if not isinstance(record, dict):
        raise InputError("run.json is damaged: it does not hold an object")
    return record


def lookup(record: object, dotted: str) -> object:
    """A field of nested run.json objects by dotted path, or None when it is absent."""
    for part in dotted.split("."):
        if not isinstance(record, dict) or part not in record:
            return None
        record = record[part]
    return record


def lookup_list(record: object, dotted: str) -> list:
    """A list field of run.json, or an empty list when it is absent."""
    value = lookup(record, dotted)
    return value if isinstance(value, list) else []


def person(people: dict[Key, Individual], row: dict[str, str], *columns: str) -> str:
    """The label of the individual a table row names, by the given FID and IID columns."""
    key = (row[columns[0]], row[columns[1]])
    if key not in people:
        raise InputError("A run table names an individual who is not in pedigree.txt")
    return people[key].label


def settings_section(run_json: dict) -> Section:
    """The tool version and the main options of the run."""
    tool = str(run_json.get("tool", ""))
    pairs = [
        ("tool", tool if TOOL.fullmatch(tool) else "unknown"),
        ("build", choice(lookup(run_json, "annotation.build"), BUILDS)),
        (
            "population",
            population_cell(run_json.get("population"), known_populations(run_json)),
        ),
        ("binsize_cm", number(run_json.get("binsize"))),
        ("min_dist_cm", number(run_json.get("min_dist"))),
        ("mendel_action", choice(run_json.get("mendel_action"), MENDEL_ACTIONS)),
        ("wfhbs", choice(run_json.get("wfhbs"), WFHBS_MODES)),
        ("absent_as_ref", number(run_json.get("absent_as_ref"))),
        ("absent_window_bp", number(run_json.get("absent_window"))),
    ]
    pairs += [
        (f"filter_{name}", number(lookup(run_json, f"filters.{name}")))
        for name in FILTER_SETTINGS
    ]
    return Section("settings", ("setting", "value"), [tuple(p) for p in pairs])


def counts_section(run_json: dict, people: dict[Key, Individual]) -> Section:
    """Counts of individuals, markers and VCF records at each stage."""
    individuals = list(people.values())
    pairs = [
        ("groups", str(len({p.family for p in individuals}))),
        ("individuals", str(len(individuals))),
        ("genotyped", str(sum(p.genotyped for p in individuals))),
        ("affected", str(sum(p.affected == "yes" for p in individuals))),
        (
            "affected_genotyped",
            str(sum(p.affected == "yes" and p.genotyped for p in individuals)),
        ),
        ("vcf_files", str(len(lookup_list(run_json, "vcfs")))),
        (
            "vcf_samples_unused",
            str(len(lookup_list(run_json, "sample_matching.unused_vcf_samples"))),
        ),
    ]
    pairs += [
        (f"markers_{n}", number(lookup(run_json, f"markers.{n}")))
        for n in MARKER_COUNTS
    ]
    pairs.append(("mendel_error_genotypes", number(run_json.get("mendel_errors"))))
    pairs += [(f"vcf_{n}", number(lookup(run_json, f"vcf.{n}"))) for n in VCF_COUNTS]
    uncovered = lookup_list(run_json, "vcf.uncovered_chromosomes")
    pairs.append(
        (
            "vcf_uncovered_chromosomes",
            ",".join(c for c in uncovered if c in CHROMOSOMES) or "none",
        )
    )
    return Section("counts", ("count", "value"), [tuple(p) for p in pairs])


def individuals_section(people: dict[Key, Individual]) -> Section:
    """Each individual's position in the pedigree."""
    rows = [
        (
            p.label,
            p.family,
            str(p.generation),
            "yes" if p.founder else "no",
            p.sex,
            p.affected,
            "yes" if p.genotyped else "no",
            p.father,
            p.mother,
        )
        for p in people.values()
    ]
    header = (
        "label", "group", "generation", "founder", "sex", "affected", "typed",
        "father", "mother",
    )  # fmt: skip
    return Section("individuals", header, rows)


def mendel_check_word(text: str) -> str:
    """The summary's word for a `Checks_Conducted` text, or `other`."""
    return next((word for start, word in MENDEL_CHECKS if start in text), "other")


def mendel_section(run_dir: Path, people: dict[Key, Individual]) -> Section:
    """Mendel errors per individual."""
    rows = [
        (
            person(people, r, "FID", "IID"),
            cell_number(r["ME_Freq"]),
            cell_number(r["ME_Rate"]),
            mendel_check_word(r["Checks_Conducted"]),
        )
        for r in read_table(run_dir / "MendelErrorsPerSample.txt", MENDEL_COLUMNS)
    ]
    return Section(
        "mendel_errors",
        ("label", "errors", "rate", "checks"),
        rows,
        "Genotypes that are Mendel errors, counted against the child.",
    )


def call_rate_section(run_dir: Path, people: dict[Key, Individual]) -> Section:
    """Call rate and heterozygosity per genotyped individual."""
    rows = [
        (
            person(people, r, "FID", "IID"),
            cell_number(r["CalRate"]),
            cell_number(r["Hom"]),
            cell_number(r["Het"]),
            cell_number(r["Miss"]),
        )
        for r in read_table(run_dir / "genotypeCallRateHomHetMiss.txt", CALL_COLUMNS)
    ]
    return Section("call_rates", ("label", "call_rate", "hom", "het", "miss"), rows)


def sex_flag_word(text: str) -> str:
    """`ok`, `na`, `not checked`, `unknown` or `flagged`; the reason is not copied.

    `unknown` is an individual of unknown recorded sex who was not genotyped.
    """
    if text in {"ok", "na"}:
        return text
    if text.startswith("not checked"):
        return "not checked"
    return "unknown" if text == UNKNOWN_NOT_GENOTYPED else "flagged"


def masked_individuals(run_json: dict) -> set[Key]:
    """The (FID, IID) of the individuals whose X calls were set missing."""
    return {
        (str(item.get("fid")), str(item.get("iid")))
        for item in lookup_list(run_json, "x_masked")
        if isinstance(item, dict)
    }


def sex_section(
    run_dir: Path, people: dict[Key, Individual], run_json: dict
) -> Section:
    """The absolute sex check of each individual."""
    masked = masked_individuals(run_json)
    rows = []
    for r in read_table(run_dir / "chrX_HetRatioPerSample.txt", SEX_COLUMNS):
        key = (r["FID"], r["IID"])
        rows.append(
            (
                person(people, r, "FID", "IID"),
                choice(r["Sex"], SEX_WORDS),
                choice(r["InferredSex"], SEX_WORDS),
                cell_number(r["HetRatioX"]),
                cell_number(r["XCalls"]),
                cell_number(r["AutoCalls"]),
                sex_flag_word(r["Flag"]),
                "yes" if key in masked else "no",
            )
        )
    header = (
        "label", "recorded", "inferred", "het_ratio_x", "x_calls", "autosome_calls",
        "check", "x_masked",
    )  # fmt: skip
    return Section("sex_check", header, rows)


def relatedness_section(
    run_dir: Path, people: dict[Key, Individual], run_json: dict
) -> list[Section]:
    """The relatedness check's outcome and its flagged pairs."""
    check = lookup(run_json, "relatedness")
    check = check if isinstance(check, dict) else {}
    status = str(check.get("status", "off"))
    state = status if status in {"run", "off"} else "not run"
    summary = Section(
        "relatedness",
        ("setting", "value"),
        [
            ("policy", choice(check.get("policy", "off"), POLICIES)),
            ("state", "checked" if state == "run" else state),
            ("markers", number(check.get("markers"))),
            ("span_cm", number(check.get("span_cm"))),
            ("pairs", number(check.get("pairs"))),
            ("flagged", str(len(lookup_list(check, "flagged")))),
        ],
    )
    path = run_dir / "relatedness.txt"
    # A rerun with the check off leaves an older table in the folder; ignore it.
    rows = []
    for r in read_table(path, RELATEDNESS_COLUMNS) if state == "run" else []:
        if r["Flagged"] != "Yes":
            continue
        rows.append(
            (
                person(people, r, "FID1", "IID1"),
                person(people, r, "FID2", "IID2"),
                choice(r["Expected"], RELATIONSHIPS),
                choice(r["Observed"], RELATIONSHIPS),
                cell_number(r["ExpectedKinship"]),
                cell_number(r["ObservedKinship"]),
                cell_number(r["IBS0"]),
                cell_number(r["Markers"]),
            )
        )
    header = (
        "label_1", "label_2", "expected", "observed", "expected_kinship",
        "observed_kinship", "ibs0", "markers",
    )  # fmt: skip
    return [summary, Section("relatedness_flagged", header, rows)]


def population_section(run_dir: Path, known: Collection[str]) -> Section:
    """Each population's fit to the family, best first, and which one was chosen."""
    rows = [
        (
            cell_number(r["rank"]),
            population_cell(r["population"], known),
            cell_number(r["mean_log_likelihood"]),
            cell_number(r["gap"]),
            cell_number(r["gap_se"]),
            cell_number(r["correlation"]),
            "yes" if r["chosen"] == "yes" else "no",
            "ok" if r["status"] == "ok" else "not ok",
        )
        for r in read_table(run_dir / "populationFit.txt", POPULATION_COLUMNS)
    ]
    header = (
        "rank", "population", "mean_log_likelihood", "gap", "gap_se", "correlation",
        "chosen", "status",
    )  # fmt: skip
    return Section("population_fit", header, rows)


def chromosome_section(run_dir: Path) -> Section:
    """Markers available, selected and with Mendel errors, per chromosome."""
    totals = {
        r["Chr"]: r
        for r in read_table(run_dir / "SNP_TotalCountPerChromosome.txt", COUNT_COLUMNS)
    }
    errors = {
        r["Chr"]: r
        for r in read_table(run_dir / "MendelErrorsPerChromosome.txt", ERROR_COLUMNS)
    }
    rows = []
    for r in read_table(
        run_dir / "SNP_SelectedCountPerChromosome.txt", SELECTED_COLUMNS
    ):
        chrom = "X" if r["Chr"] == "23" else r["Chr"]
        if chrom not in CHROMOSOMES:
            continue
        rows.append(
            (
                chrom,
                cell_number(totals.get(r["Chr"], {}).get("#_SNPs", "")),
                cell_number(r["#_SNPs"]),
                cell_number(r["Average_Heterozygosity"]),
                cell_number(errors.get(r["Chr"], {}).get("ME_Freq", "")),
            )
        )
    header = (
        "chromosome",
        "markers",
        "selected",
        "mean_heterozygosity",
        "mendel_error_markers",
    )
    return Section("chromosomes", header, rows)


def lod_sections(paths: list[Path]) -> list[Section]:
    """The peak and every position of each model, from MERLIN tables, by cM."""
    rows = lod.read_lod_tables(paths)
    parametric = [r for r in rows if r.kind == "parametric"]
    nonparametric = [r for r in rows if r.kind == "nonparametric"]
    sections = []
    if parametric:
        sections.append(
            Section(
                "lod_parametric",
                ("chromosome", "cm", "model", "lod"),
                [(r.chrom, f"{r.cm:g}", r.model, *r.values) for r in parametric],
                "Positions are in cM.",
            )
        )
    if nonparametric:
        sections.append(
            Section(
                "lod_nonparametric",
                ("chromosome", "cm", "analysis", "zscore", "lod", "exact_lod"),
                [(r.chrom, f"{r.cm:g}", r.model, *r.values) for r in nonparametric],
                "Positions are in cM.",
            )
        )
    return sections + [peak_section(rows)] if rows else sections


def peak_section(rows: list[lod.LodRow]) -> Section:
    """The highest LOD of each chromosome and model."""
    groups: dict[tuple[str, str, str], list[lod.LodRow]] = {}
    for r in rows:
        groups.setdefault((r.kind, r.model, r.chrom), []).append(r)
    peaks = []
    for (kind, model, chrom), group in groups.items():
        best = lod.peak(group)
        if best is not None:
            peaks.append(
                (kind, model, chrom, f"{best.cm:g}", f"{lod.lod_value(best):g}")
            )
    return Section(
        "lod_peaks",
        ("kind", "model", "chromosome", "cm", "lod"),
        peaks,
        "The highest finite LOD of each chromosome and model.",
    )


def build_summary(run_dir: Path, lod_tables: list[Path]) -> RedactedSummary:
    """The summary of the run in `run_dir`, checked to hold no name or path."""
    run_json = read_run_json(run_dir)
    pedigree = read_pedigree_rows(run_dir)
    people = label_individuals(pedigree)
    sections = [
        settings_section(run_json),
        counts_section(run_json, people),
        individuals_section(people),
        mendel_section(run_dir, people),
        call_rate_section(run_dir, people),
        sex_section(run_dir, people, run_json),
        *relatedness_section(run_dir, people, run_json),
        population_section(run_dir, known_populations(run_json)),
        chromosome_section(run_dir),
        *lod_sections(lod_tables),
    ]
    return RedactedSummary(sections)


def forbidden_texts(run_dir: Path, lod_tables: list[Path]) -> set[str]:
    """Every name and path of the run that the summary must not contain."""
    pedigree = read_pedigree_rows(run_dir)
    names = {part for row in pedigree for part in (row.fid, row.iid, row.pid, row.mid)}
    names.discard("0")
    return guard.identifiers(names, read_run_json(run_dir), lod_tables)
