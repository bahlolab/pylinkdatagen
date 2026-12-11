"""Shared inputs and readers for the tests against the r997-tiebreak oracle.

Each oracle run is named as in `tests/oracle/scenarios.toml`. `ORACLE_RUNS` records,
per run, which inputs r997 read and the Mendel, WFHBS and selection settings it
used, so the reader, QC, selection and writer tests all start from the same place.
"""

import dataclasses
import functools
import os
import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import pytest

from pylinkdatagen.io import annotation, pedigree
from pylinkdatagen.io.genotypes import brlmm, illumina
from pylinkdatagen.match import intersect, recode_illumina
from pylinkdatagen.model import Genotypes, Markers, Pedigree, SampleMap
from pylinkdatagen.options import MendelAction, WfhbsMode
from pylinkdatagen.qc import (
    MendelCheck,
    apply_mendel_action,
    mendel_errors,
    qc_inputs,
    remove_wfhbs,
)
from pylinkdatagen.tables import (
    Table,
    write_call_rates,
    write_pedigree_table,
    write_sex_chromosome_tables,
)

CACHE = Path(
    os.environ.get("PYLINKDATAGEN_CACHE", Path.home() / ".cache" / "pylinkdatagen")
)
DATA = CACHE / "data"
RUNS = CACHE / "oracle" / "r997-tiebreak" / "seed0"
SMITH = DATA / "smith" / "smith_kr_et_al_2011_test_data"
AFFY_ANNOT = DATA / "annot" / "mappingfiles_affy_build37" / "annot6.txt"
AFFY_CALLS = DATA / "affy" / "testdata" / "calls.txt"
HAPMAP2U = DATA / "annot" / "mps" / "annotHapMap2U.txt"
HAPMAP3U = DATA / "annot" / "mps" / "annotHapMap3U.txt"
ILLUMINA_610 = DATA / "annot" / "annotIllumina" / "annot610.txt"
PROBE_ID_ANNOT = CACHE / "derived" / "annot610_probe_ids.txt"
"""`annot610.txt` with each probe ID changed as the oracle scenario changes it."""
DIGITS_REVERSED = str.maketrans("0123456789", "9876543210")


def probe_id(rs_name: str) -> str:
    """The probe ID the scenario gives an rs name: `P_` and each digit d as 9-d."""
    return "P_" + rs_name.translate(DIGITS_REVERSED)


PROBE_ID_RUNS = ("illumina_famT_probe_ids", "illumina_famT_probe_ids_gpf")
"""Oracle runs that read `PROBE_ID_ANNOT`, so r997 prints probe IDs in most outputs."""
PROBE_NAME = re.compile(r"P_rs(\d+)")


def r997_text(path: Path) -> str:
    """An r997 output's text, with probe IDs changed back to the rs names.

    The port prints the rs name in every output (divergence 48), where r997 prints the
    probe ID in most. Files of other runs are returned as they are.
    """
    text = path.read_text()
    if not any(run in path.parts for run in PROBE_ID_RUNS):
        return text
    return PROBE_NAME.sub(lambda m: "rs" + m[1].translate(DIGITS_REVERSED), text)


def probe_id_annotation_text() -> str:
    """The 610 annotation as the scenario rewrites it.

    Every probe ID (column 1) changes, and every seventh row takes the cM (column 5)
    and position (column 6) of the row before it when both are on one chromosome.
    """
    header, *rows = ILLUMINA_610.read_text().splitlines(keepends=True)
    changed = []
    previous: list[str] = []
    for line, row in enumerate(rows, start=2):
        fields = row.split("\t")
        fields[0] = probe_id(fields[0])
        if line % 7 == 0 and previous and fields[2] == previous[2]:
            fields[4], fields[5] = previous[4], previous[5]
        previous = fields
        changed.append("\t".join(fields))
    return header + "".join(changed)


@functools.cache
def build_probe_id_annotation() -> Path:
    """Write `PROBE_ID_ANNOT` once per session if it is missing or differs.

    The text goes to a temporary file first and `os.replace` moves it into place, so
    a failed write leaves no partial file behind.
    """
    text = probe_id_annotation_text()
    if PROBE_ID_ANNOT.exists() and PROBE_ID_ANNOT.read_text() == text:
        return PROBE_ID_ANNOT
    PROBE_ID_ANNOT.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(dir=PROBE_ID_ANNOT.parent, suffix=".tmp")
    try:
        with os.fdopen(descriptor, "w") as handle:
            handle.write(text)
        os.replace(temporary, PROBE_ID_ANNOT)
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise
    return PROBE_ID_ANNOT


@dataclass(frozen=True)
class Scenario:
    """Reader inputs of an oracle run, in r997 terms, and counts from its log."""

    data: str
    ped: str
    samples: str
    annot: Path
    pop: str = "CEU"
    calls: Path | None = None
    regions: str | None = None
    min_maf: float | None = None
    pop_het_test: bool = False
    log: dict[str, int] = field(default_factory=dict)


AFFY = Scenario(
    "a",
    "ped1.ped",
    "wsf",
    AFFY_ANNOT,
    calls=AFFY_CALLS,
    log={"total": 934088, "usable": 931888, "absent_annot": 1933, "matched": 904667},
)
SCENARIOS = {
    "affy_all": AFFY,
    "affy_regions_maf": dataclasses.replace(
        AFFY, regions="1,5,22", min_maf=0.1, log={}
    ),
    "affy_freq_pophet": dataclasses.replace(AFFY, pop="YRI", pop_het_test=True, log={}),
    "affy_regions_x": dataclasses.replace(AFFY, regions="2,7,X", log={}),
    "affy_wfhbs_union_fams": dataclasses.replace(
        AFFY, ped="affy_fams.ped", samples="affy_fams.ws"
    ),
    "affy_wfhbs_inter_fams": dataclasses.replace(
        AFFY, ped="affy_fams3.ped", samples="affy_fams3.ws"
    ),
    "mps_famA": Scenario("m", "famA.ped", "famA.ws", HAPMAP2U),
    "mps_famT": Scenario("m", "famT.ped", "famT.ws", HAPMAP2U),
    "mps_famM": Scenario("m", "famM.ped", "famM.ws", HAPMAP2U),
    "mps_famM_hapmap3": Scenario(
        "m", "famM.ped", "famM.ws", HAPMAP3U, pop="TSI", log={"usable": 1380879}
    ),
    "illumina_famA_610": Scenario("i", "famA.ped", "famA.wsl", ILLUMINA_610),
    "illumina_famT_probe_ids": Scenario("i", "famT.ped", "famT.wsl", PROBE_ID_ANNOT),
    "illumina_famT_610": Scenario(
        "i",
        "famT.ped",
        "famT.wsl",
        ILLUMINA_610,
        log={
            "usable": 578249,
            "absent_annot": 16506,
            "matched": 575837,
            "unrecoded": 0,
        },
    ),
}
"""Reader inputs by name; most share their name with the oracle run."""


@dataclass(frozen=True)
class OracleRun:
    """What an oracle run did after reading: its Mendel action and selection."""

    inputs: str
    action: MendelAction = MendelAction.REMOVE_SNPS
    binsize: float = 0.3
    min_dist: float | None = None
    seed: int | None = None
    wfhbs: WfhbsMode = WfhbsMode.OFF
    """r997 `-removeWFHBS`, run after the Mendel action."""

    @property
    def scenario(self) -> Scenario:
        return SCENARIOS[self.inputs]


ORACLE_RUNS = {
    "affy_all": OracleRun("affy_all"),
    "affy_keep_bin0": OracleRun("affy_all", MendelAction.KEEP, binsize=0),
    "affy_gpf_random": OracleRun("affy_all", MendelAction.REMOVE_GPF, seed=12345),
    "affy_wfhbs": OracleRun("affy_all", wfhbs=WfhbsMode.UNION),
    "affy_wfhbs_union_fams": OracleRun("affy_wfhbs_union_fams", wfhbs=WfhbsMode.UNION),
    "affy_wfhbs_inter_fams": OracleRun(
        "affy_wfhbs_inter_fams", wfhbs=WfhbsMode.INTERSECTION
    ),
    "affy_freq_pophet": OracleRun("affy_freq_pophet"),
    "affy_regions_maf": OracleRun("affy_regions_maf", binsize=0.5, min_dist=0.3),
    "affy_random_seed7_bin05": OracleRun("affy_all", binsize=0.5, min_dist=0.1, seed=7),
    "affy_random_default_seed_regions": OracleRun("affy_regions_x", seed=12345),
    "mps_famA": OracleRun("mps_famA"),
    "mps_famT": OracleRun("mps_famT"),
    "mps_famM": OracleRun("mps_famM"),
    "mps_famM_hapmap3": OracleRun("mps_famM_hapmap3"),
    "mps_famM_random": OracleRun("mps_famM", binsize=0.2, min_dist=0.05, seed=2026),
    "illumina_famA_610": OracleRun("illumina_famA_610"),
    "illumina_famT_610": OracleRun("illumina_famT_610"),
    "illumina_famT_probe_ids": OracleRun("illumina_famT_probe_ids"),
    "illumina_famT_probe_ids_gpf": OracleRun(
        "illumina_famT_probe_ids", MendelAction.REMOVE_GPF
    ),
}


def oracle_run_dir(name: str) -> Path:
    """The directory of a cached oracle run; skips the test when it is absent."""
    run = RUNS / name
    if not (run / "manifest.json").exists() or not DATA.exists():
        pytest.skip(f"no oracle run at {run}; see docs/testing.md")
    return run


@dataclass(frozen=True)
class ReaderRun:
    """What the readers produce for a scenario, as r997 holds it before Mendel."""

    pedigree: Pedigree
    samples: SampleMap
    markers: Markers
    genotypes: Genotypes
    counts: dict[str, int]


def read_samples(path: Path) -> SampleMap:
    if path.suffix == ".wsl":
        return pedigree.read_which_samples_list(path)
    return pedigree.read_which_samples_file(path)


def run_readers(scenario: Scenario, run: Path, out: Path) -> ReaderRun:
    """Read a scenario's inputs as r997 does and write the early tables to `out`."""
    frame = pedigree.read_pedigree(run / scenario.ped, header="legacy")
    samples = read_samples(run / scenario.samples)
    pedigree.check_sample_count(frame, samples)
    write_pedigree_table(out / Table.PEDIGREE, frame, samples)
    ped = pedigree.build_pedigree(frame)
    ids = pedigree.sample_ids(frame, samples)

    if scenario.annot == PROBE_ID_ANNOT:
        build_probe_id_annotation()
    markers, annot_report = annotation.read_annotation(scenario.annot)
    markers = annotation.filter_annotation(
        markers,
        scenario.pop,
        regions=scenario_regions(scenario),
        min_maf=scenario.min_maf,
        pop_het_test=scenario.pop_het_test,
    )
    write_sex_chromosome_tables(out, markers, scenario.pop)
    counts = {"total": annot_report.total_lines, "usable": markers.frame.height}
    markers = annotation.dedupe_last(markers)

    if scenario.data == "i":
        paths = illumina.final_report_paths(f"{SMITH}/", samples)
        reports = [illumina.read_final_report(p) for p in paths]
        allele_calls, tallies = illumina.combine_final_reports(reports, ids)
        markers, allele_calls, match = intersect(markers, allele_calls)
        markers, genotypes, counts["unrecoded"] = recode_illumina(markers, allele_calls)
    else:
        columns = [samples.columns[i] for i in samples.genotyped()]
        calls = scenario.calls or run / "calls.brlmm"
        geno, tallies = brlmm.read_brlmm(
            calls, columns, ids, affy_only=scenario.data == "a"
        )
        markers, genotypes, match = intersect(markers, geno)
    assert isinstance(genotypes, Genotypes)
    write_call_rates(out / Table.CALL_RATES, ids, tallies)
    counts["absent_annot"] = match.absent_from_annotation
    counts["matched"] = match.matched
    return ReaderRun(ped, samples, markers, genotypes, counts)


def scenario_regions(scenario: Scenario) -> annotation.Regions | None:
    """The scenario's `-regions`, parsed."""
    return annotation.parse_regions(scenario.regions) if scenario.regions else None


def check_mendel(read: ReaderRun) -> MendelCheck:
    """The Mendel check on what the readers produced."""
    return mendel_errors(
        qc_inputs(read.markers, read.genotypes, read.pedigree, read.samples)
    )


def apply_qc_actions(
    oracle: OracleRun, markers: Markers, check: MendelCheck
) -> tuple[Markers, Genotypes]:
    """Markers and genotypes after the run's Mendel action and WFHBS removal."""
    kept, genotypes = apply_mendel_action(markers, check, oracle.action)
    return remove_wfhbs(kept, genotypes, check, oracle.wfhbs)


def checked_markers(oracle: OracleRun, read: ReaderRun) -> tuple[Markers, Genotypes]:
    """The Mendel check on what the readers produced, then `apply_qc_actions`."""
    return apply_qc_actions(oracle, read.markers, check_mendel(read))
