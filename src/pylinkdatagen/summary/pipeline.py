"""The redacted summary of a finished `linkdatagen run` folder, as sections of text.

Everything here is built from counts, numbers and a few fixed words. No text from a
run folder is copied unless it passes a check for plain words (`plain_word`), and
individuals appear only as the labels of `summary.labels`. Family IDs, individual
IDs, VCF sample names, marker names and paths are read only to join tables and to
test the result (`summary.guard`); they are never written.
"""

import csv
import json
import re
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from pylinkdatagen.errors import InputError
from pylinkdatagen.summary import guard, lod
from pylinkdatagen.summary.labels import Individual, PedigreeRow, label_individuals

Row = tuple[str, ...]
Key = tuple[str, str]

PLAIN_WORD = re.compile(r"^[A-Za-z0-9_.+\-]{1,40}$")
TOOL = re.compile(r"^linkdatagen [0-9][A-Za-z0-9_.+\-]*$")
NUMBER = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")
CHROMOSOMES = {*(str(n) for n in range(1, 24)), "X"}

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


def plain_word(value: object, fallback: str = "redacted") -> str:
    """`value` if it is short plain text of letters, digits and `_.+-`, else a marker."""
    text = str(value)
    return text if PLAIN_WORD.match(text) else fallback


def number(value: object) -> str:
    """A count or a measurement as text; `NA` for anything else."""
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int | float):
        return str(value)
    if isinstance(value, str) and NUMBER.match(value.strip()):
        return value.strip()
    return "NA"


def cell_number(text: str) -> str:
    """A table cell that should be a number, `NA` when it is not."""
    text = text.strip()
    return text if NUMBER.match(text) else "NA"


def read_table(path: Path) -> list[dict[str, str]]:
    """The rows of a tab-separated run table, keyed by its header names."""
    if not path.is_file():
        raise InputError(f"{path.name} is not in the run folder; was the run finished?")
    with path.open(newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if not rows:
        return []
    header = rows[0]
    return [dict(zip(header, cells, strict=False)) for cells in rows[1:] if cells]


def read_pedigree_rows(run_dir: Path) -> list[PedigreeRow]:
    """The individuals of `pedigree.txt`, in file order."""
    rows = []
    for row in read_table(run_dir / "pedigree.txt"):
        try:
            rows.append(
                PedigreeRow(
                    fid=row["FID"],
                    iid=row["IID"],
                    pid=row["PID"],
                    mid=row["MID"],
                    sex=row["Sex"],
                    affected=row["AffStat"],
                    genotyped=row["Genotyped?"] == "Yes",
                )
            )
        except KeyError as error:
            raise InputError(
                f"pedigree.txt has no column {error.args[0]}; is it from this tool?"
            ) from error
    if not rows:
        raise InputError("pedigree.txt has no individuals")
    return rows


def read_run_json(run_dir: Path) -> dict:
    """`run.json`, which is read for counts and settings and to know what to hide."""
    path = run_dir / "run.json"
    if not path.is_file():
        raise InputError("run.json is not in the run folder; was the run finished?")
    return json.loads(path.read_text())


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
        ("tool", tool if TOOL.match(tool) else "unknown"),
        ("build", plain_word(lookup(run_json, "annotation.build"))),
        ("population", plain_word(run_json.get("population"))),
        ("binsize_cm", number(run_json.get("binsize"))),
        ("min_dist_cm", number(run_json.get("min_dist"))),
        ("mendel_action", plain_word(run_json.get("mendel_action"))),
        ("wfhbs", plain_word(run_json.get("wfhbs"))),
        ("absent_as_ref", number(run_json.get("absent_as_ref"))),
        ("absent_window_bp", number(run_json.get("absent_window"))),
    ]
    filters = run_json.get("filters", {})
    pairs += [(f"filter_{name}", number(filters.get(name))) for name in FILTER_SETTINGS]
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
        ("vcf_files", str(len(run_json.get("vcfs", [])))),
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
        for r in read_table(run_dir / "MendelErrorsPerSample.txt")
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
        for r in read_table(run_dir / "genotypeCallRateHomHetMiss.txt")
    ]
    return Section("call_rates", ("label", "call_rate", "hom", "het", "miss"), rows)


def sex_flag_word(text: str) -> str:
    """`ok`, `na`, `not checked` or `flagged`; the reason text is not copied."""
    if text in {"ok", "na"}:
        return text
    return "not checked" if text.startswith("not checked") else "flagged"


def sex_section(
    run_dir: Path, people: dict[Key, Individual], run_json: dict
) -> Section:
    """The absolute sex check of each individual."""
    masked = {
        (item["fid"], item["iid"]) for item in run_json.get("x_masked", []) if item
    }
    rows = []
    for r in read_table(run_dir / "chrX_HetRatioPerSample.txt"):
        key = (r["FID"], r["IID"])
        rows.append(
            (
                person(people, r, "FID", "IID"),
                plain_word(r["Sex"]),
                plain_word(r["InferredSex"]),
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
    check = run_json.get("relatedness") or {}
    status = str(check.get("status", "off"))
    state = status if status in {"run", "off"} else "not run"
    summary = Section(
        "relatedness",
        ("setting", "value"),
        [
            ("policy", plain_word(check.get("policy", "off"))),
            ("state", "checked" if state == "run" else state),
            ("markers", number(check.get("markers"))),
            ("span_cm", number(check.get("span_cm"))),
            ("pairs", number(check.get("pairs"))),
            ("flagged", str(len(check.get("flagged", [])))),
        ],
    )
    path = run_dir / "relatedness.txt"
    rows = []
    for r in read_table(path) if path.is_file() else []:
        if r["Flagged"] != "Yes":
            continue
        rows.append(
            (
                person(people, r, "FID1", "IID1"),
                person(people, r, "FID2", "IID2"),
                plain_word(r["Expected"], "other"),
                plain_word(r["Observed"], "other"),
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


def population_section(run_dir: Path) -> Section:
    """Each population's fit to the family, best first, and which one was chosen."""
    rows = [
        (
            r["rank"],
            plain_word(r["population"]),
            cell_number(r["mean_log_likelihood"]),
            cell_number(r["gap"]),
            cell_number(r["gap_se"]),
            cell_number(r["correlation"]),
            "yes" if r["chosen"] == "yes" else "no",
            "ok" if r["status"] == "ok" else "not ok",
        )
        for r in read_table(run_dir / "populationFit.txt")
    ]
    header = (
        "rank", "population", "mean_log_likelihood", "gap", "gap_se", "correlation",
        "chosen", "status",
    )  # fmt: skip
    return Section("population_fit", header, rows)


def chromosome_section(run_dir: Path) -> Section:
    """Markers available, selected and with Mendel errors, per chromosome."""
    totals = {
        r["Chr"]: r for r in read_table(run_dir / "SNP_TotalCountPerChromosome.txt")
    }
    errors = {
        r["Chr"]: r for r in read_table(run_dir / "MendelErrorsPerChromosome.txt")
    }
    rows = []
    for r in read_table(run_dir / "SNP_SelectedCountPerChromosome.txt"):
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
        population_section(run_dir),
        chromosome_section(run_dir),
        *lod_sections(lod_tables),
    ]
    return RedactedSummary(sections)


def forbidden_texts(run_dir: Path, lod_tables: list[Path]) -> set[str]:
    """Every name and path of the run that the summary must not contain."""
    pedigree = read_pedigree_rows(run_dir)
    names = {part for row in pedigree for part in (row.fid, row.iid, row.pid, row.mid)}
    names.discard("0")
    return guard.identifiers(names, read_run_json(run_dir), [run_dir, *lod_tables])
