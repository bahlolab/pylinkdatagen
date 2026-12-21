#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Write the validation table of docs/credits.md from the committed oracle files.

    uv run scripts/validation_report.py           # rewrite the table in docs/credits.md
    uv run scripts/validation_report.py --check   # exit 1 when the committed table is stale

The table lists each scenario of tests/oracle/scenarios.toml with what it covers, how
many output files tests/oracle/golden.json holds for it, and which oracle tests compare
the port with it. The tests are found by reading their source for the scenario name,
so the table reflects what the repository checks and never a local test result. The
text depends only on committed files, so every machine writes the same page.

The page holds the table between two marker comments, and everything outside them is
written by hand.
"""

import argparse
import json
import re
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ORACLE = ROOT / "tests" / "oracle"
TESTS = ROOT / "tests"
PAGE = ROOT / "docs" / "credits.md"
BEGIN = "<!-- validation-table:begin (written by scripts/validation_report.py) -->"
END = "<!-- validation-table:end -->"
REGENERATE = "uv run scripts/validation_report.py"

# The oracle test modules and the stage of the pipeline each one compares.
STAGES = {
    "test_readers_oracle.py": "readers",
    "test_qc_oracle.py": "Mendel and call-rate checks",
    "test_selection_oracle.py": "marker selection",
    "test_writers_oracle.py": "writer files",  # the label is set per scenario
    "test_freq_oracle.py": "allele frequencies",
    "test_pop_tests_oracle.py": "population tests",
    "test_finalreport_oracle.py": "`run --finalreport`",
}
# Tests that run every key of `ORACLE_RUNS` in tests/oracle_support.py.
ORACLE_RUNS_STAGES = ("test_qc_oracle.py", "test_selection_oracle.py")
DATA_TYPES = {"a": "Affymetrix", "i": "Illumina", "m": "sequencing VCF"}
# Options that name files or the data type, left out of the options column.
FILE_OPTIONS = {
    "-data",
    "-pedfile",
    "-whichSamplesFile",
    "-whichSamplesList",
    "-callFile",
    "-callDir",
    "-annotDir",
    "-outputDir",
    "-chip",
}


def load_scenarios() -> list[dict]:
    """The scenarios of tests/oracle/scenarios.toml, in file order."""
    return tomllib.loads((ORACLE / "scenarios.toml").read_text())["scenario"]


def load_golden() -> dict:
    """The committed golden file."""
    return json.loads((ORACLE / "golden.json").read_text())


def pinned_versions() -> dict[str, str]:
    """The Perl versions pinned by the oracle Containerfile."""
    text = (ORACLE / "Containerfile").read_text()
    arg = {m[1]: m[2] for m in re.finditer(r"^ARG (\w+)=(\S+)", text, re.MULTILINE)}
    return {
        "r997 (SHA-256 of the release archive)": arg["R997_SHA256"],
        "main (commit of bahlolab/linkdatagen)": arg["MAIN_COMMIT"],
        "devel (commit of bahlolab/linkdatagen)": arg["DEVEL_COMMIT"],
    }


def linkdatagen_commands(scenario: dict) -> list[str]:
    """The steps that run linkdatagen.pl."""
    return [s for s in scenario["steps"] if s.startswith("{ldg}")]


def option_list(command: str) -> list[str]:
    """The options of a linkdatagen.pl command that are not file names."""
    tokens = command.split()[1:]
    found: list[str] = []
    i = 0
    while i < len(tokens):
        flag = tokens[i]
        has_value = i + 1 < len(tokens) and not tokens[i + 1].startswith("-")
        if flag not in FILE_OPTIONS:
            found.append(f"{flag} {tokens[i + 1]}" if has_value else flag)
        i += 2 if has_value else 1
    return found


def describe_all_options(scenario: dict) -> str:
    """The options of every linkdatagen.pl step.

    Options all steps share come first. When steps differ, what is left of each
    step follows after "then", with a slash between the steps.
    """
    steps = [option_list(c) for c in linkdatagen_commands(scenario)]
    common = [o for o in steps[0] if all(o in step for step in steps)]
    varying = [", ".join(f"`{o}`" for o in step if o not in common) for step in steps]
    distinct = [v for v in dict.fromkeys(varying) if v]
    parts = [", ".join(f"`{o}`" for o in common)]
    if len(distinct) == 1:
        parts.append(distinct[0])
    elif distinct:
        parts.append("one step each with " + " / ".join(distinct))
    return ", ".join(p for p in parts if p) or "defaults"


def describe_input(scenario: dict) -> str:
    """The data type and chip or annotation of a scenario."""
    steps = " ".join(scenario["steps"])
    data = re.search(r"-data (\w)", steps)
    chip = re.search(r"-chip (\w+)", steps)
    annot = re.search(r"-annotfile \S*/(\w+)\.txt", steps) or re.search(
        r"-annotDir \S*/(\w+)", steps
    )
    parts = [DATA_TYPES[data[1]] if data else "unknown"]
    if annot:
        parts.append(annot[1])
    if chip:
        parts.append(f"chip {chip[1]}")
    return ", ".join(parts)


def oracle_runs_keys() -> set[str]:
    """The scenario names that `ORACLE_RUNS` holds in tests/oracle_support.py."""
    text = (TESTS / "oracle_support.py").read_text()
    block = text.split("ORACLE_RUNS = {", 1)[1].split("\n}\n", 1)[0]
    return set(re.findall(r'^    "(\w+)":', block, re.MULTILINE))


def writer_programs(source: str) -> dict[str, tuple[str, ...]]:
    """The programs each scenario of `WRITER_PROGRAMS` in the writer tests writes."""
    block = source.split("WRITER_PROGRAMS = {", 1)[1].split("\n}\n", 1)[0]
    both = ("merlin", "plink")
    programs = {}
    for name, value in re.findall(r'^    "(\w+)": (.+),$', block, re.MULTILINE):
        programs[name] = (
            both if value == "BOTH" else tuple(re.findall(r'"(\w+)"', value))
        )
    return programs


def writer_label(programs: tuple[str, ...]) -> str:
    """The stage label for the programs whose files the writer tests compare."""
    names = {"merlin": "MERLIN", "plink": "PLINK"}
    return (
        " and ".join(names[p] for p in ("merlin", "plink") if p in programs) + " files"
    )


def stages_for(name: str, sources: dict[str, str], runs: set[str]) -> list[str]:
    """The pipeline stages whose oracle tests check a scenario, in a fixed order."""
    writers = writer_programs(sources["test_writers_oracle.py"])
    found = []
    for module, stage in STAGES.items():
        if module == "test_writers_oracle.py":
            if name in writers:
                found.append(writer_label(writers[name]))
            continue
        named = re.search(rf'["\']{re.escape(name)}["\']', sources[module])
        if named or (module in ORACLE_RUNS_STAGES and name in runs):
            found.append(stage)
    return found


def result_for(name: str, stages: list[str]) -> str:
    """What the repository proves for a scenario, no more than its tests check."""
    if not stages:
        return "Perl output pinned by the golden file only, no test compares the port"
    if name.endswith("_exact") and "`run --finalreport`" in stages:
        return "Whole run byte for byte, apart from documented divergences"
    return "Compared stage by stage, apart from documented divergences"


def render() -> str:
    """The generated section, from the introduction to the last pinned version."""
    golden = load_golden()
    sources = {m: (TESTS / m).read_text() for m in STAGES}
    runs = oracle_runs_keys()
    rows = []
    for scenario in load_scenarios():
        name = scenario["name"]
        stages = stages_for(name, sources, runs)
        files = len(golden["scenarios"][name]["files"])
        rows.append(
            f"| `{name}` | {describe_input(scenario)} "
            f"| {describe_all_options(scenario)} "
            f"| {files} | {', '.join(stages) or 'none'} | {result_for(name, stages)} |"
        )
    header = (
        "| Scenario | Data | Options | Output files | Stages compared | Result |\n"
        "| --- | --- | --- | --- | --- | --- |"
    )
    pins = "\n".join(f"- {k}: `{v}`" for k, v in pinned_versions().items())
    tiebreak = (
        "- r997-tiebreak: r997 with `tests/oracle/r997-tiebreak.patch` applied, "
        "which orders ties deterministically"
    )
    return (
        f"The oracle runs {len(rows)} scenarios on public data. The output file "
        "counts come from `tests/oracle/golden.json`, which holds the output "
        f"checksums of the `{golden['variant']}` runs. Each oracle test "
        "compares the port with that run, and CI checks that a fresh Perl run still "
        "matches the golden file.\n\n"
        f"{header}\n"
        + "\n".join(rows)
        + f"\n\nPinned Perl versions:\n\n{pins}\n{tiebreak}"
    )


def section() -> str:
    """The text between the markers, markers included."""
    return f"{BEGIN}\n\n{render()}\n\n{END}"


def splice(page: str, body: str) -> str:
    """The page with the text between the markers replaced by `body`."""
    start, end = page.index(BEGIN), page.index(END) + len(END)
    return page[:start] + body + page[end:]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--check", action="store_true", help="exit 1 if stale")
    args = parser.parse_args()
    page = PAGE.read_text()
    updated = splice(page, section())
    if args.check:
        if updated != page:
            sys.exit(f"{PAGE.relative_to(ROOT)} is stale. Run: {REGENERATE}")
        return
    PAGE.write_text(updated)


if __name__ == "__main__":
    main()
