"""Shared inputs and readers for the tests against the r997-tiebreak oracle.

Each oracle run is named as in `tests/oracle/scenarios.toml`. `ORACLE_RUNS` records,
per run, which inputs r997 read and the Mendel, WFHBS and selection settings it
used, so the reader, QC, selection and writer tests all start from the same place.
"""

import dataclasses
import os
import re
import warnings
from collections.abc import Sequence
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
from pylinkdatagen.run.finalreport import FinalReportWarning, read_files
from pylinkdatagen.run.finalreport import read_genotypes as read_final_reports
from pylinkdatagen.run.pipeline import keep_called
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
PROBE_ID_ANNOT = RUNS / "illumina_famT_probe_ids" / "annot" / "annot610.txt"
PROBE_ID_GPF_ANNOT = RUNS / "illumina_famT_probe_ids_gpf" / "annot" / "annot610.txt"
"""The annotation r997 read in the probe ID scenario: `annot610.txt` with each probe ID
changed, and every seventh marker moved onto its neighbour's position. It is read from
the cached oracle run, so the port and r997 read the same bytes."""
PROBE_ID_FREQ_ANNOT = RUNS / "illumina_famT_probe_ids_freq" / "annot" / "annot610.txt"
"""The same kind of annotation as `PROBE_ID_ANNOT`, from the `-freq` probe ID run."""
REVERSED_DIGITS = bytes.maketrans(b"0123456789", b"9876543210")
PROBE_ID_RUNS = (
    "illumina_famT_probe_ids",
    "illumina_famT_probe_ids_gpf",
    "illumina_famT_probe_ids_exact",
    "illumina_famT_probe_ids_freq",
)
"""Oracle runs that read the probe ID annotation, so r997 prints probe IDs in most
outputs."""
PROBE_NAME = re.compile(rb"P_rs(\d+)")


def called_markers(
    markers: Markers, reports: Sequence[Path], names: Sequence[str]
) -> set[str]:
    """The markers `linkdatagen run --finalreport` keeps because a sample has a call.

    The FinalReports are read with the port's own reader for the samples `names`.
    A call is what `recode_illumina` recodes against the annotation, and `keep_called`
    drops the markers with no call in any sample, as `run` does (entry 44). Markers
    with an insertion or deletion row in any sample are left out for every sample.
    """
    found = read_files(list(reports), names, markers)
    ids = tuple(("F", name) for name in names)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FinalReportWarning)
        kept, genotypes, _ = read_final_reports(found, names, ids, markers)
    called, _ = keep_called(kept, genotypes)
    return set(called.frame["id"].to_list())


def r997_bytes(path: Path) -> bytes:
    """An r997 output's bytes, with probe IDs changed back to the rs names.

    Only files of the cached oracle runs are accepted, never the port's outputs. The
    port prints the rs name in every output (divergence 48), where r997 prints the probe
    ID in most. Bytes are changed in place, so line endings are kept. Files of other
    runs are returned as they are.
    """
    if RUNS not in path.parents:
        raise ValueError(f"{path} is not in the cached oracle runs")
    data = path.read_bytes()
    if not any(run in path.parts for run in PROBE_ID_RUNS):
        return data
    return PROBE_NAME.sub(
        lambda m: b"rs" + m[1].translate(REVERSED_DIGITS),
        data,
    )


def r997_text(path: Path) -> str:
    """`r997_bytes` decoded, with line endings kept."""
    return r997_bytes(path).decode()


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
    "affy_freq_keep": dataclasses.replace(
        AFFY, ped="affy_founders.ped", samples="affy_founders.ws", log={}
    ),
    "affy_freq_regions": dataclasses.replace(
        AFFY,
        ped="affy_founders.ped",
        samples="affy_founders.ws",
        regions="1,22,X",
        log={},
    ),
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
    "illumina_famT_probe_ids_gpf": Scenario(
        "i", "famT.ped", "famT.wsl", PROBE_ID_GPF_ANNOT
    ),
    "illumina_famT_probe_ids_freq": Scenario(
        "i", "famT.ped", "famT.wsl", PROBE_ID_FREQ_ANNOT
    ),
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
    "affy_freq_keep": OracleRun("affy_freq_keep", MendelAction.KEEP),
    "affy_freq_regions": OracleRun("affy_freq_regions"),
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
        "illumina_famT_probe_ids_gpf", MendelAction.REMOVE_GPF
    ),
    "illumina_famT_probe_ids_freq": OracleRun("illumina_famT_probe_ids_freq"),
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
