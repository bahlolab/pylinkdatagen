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
the port with it. The stages come from the scenario lists that the comparing tests are parametrized over,
read from the test source,
so the table reflects what the repository checks and never a local test result. The
text depends only on committed files, so every machine writes the same page.

The page holds the table between two marker comments, and everything outside them is
written by hand.
"""

import argparse
import ast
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

# For each stage, the test module that compares it with r997, the module that holds
# the lists, and the module-level names in it that list the scenarios its
# comparing tests run. A scenario that a test only names, without comparing it with
# r997, is not on any of these lists and gets no stage.
SCENARIO_LISTS = {
    "readers": (
        "test_readers_oracle.py",
        "test_readers_oracle.py",
        ("READER_SCENARIOS",),
    ),
    "Mendel and call-rate checks": (
        "test_qc_oracle.py",
        "oracle_support.py",
        ("ORACLE_RUNS",),
    ),
    "marker selection": (
        "test_selection_oracle.py",
        "oracle_support.py",
        ("ORACLE_RUNS",),
    ),
    "allele frequencies": (
        "test_freq_oracle.py",
        "test_freq_oracle.py",
        ("FREQ_RUNS", "PROBE_ID_FREQ_RUN"),
    ),
    "population tests": (
        "test_pop_tests_oracle.py",
        "test_pop_tests_oracle.py",
        ("CASES",),
    ),
    "edge-case outputs": (
        "test_edge_cases_oracle.py",
        "test_edge_cases_oracle.py",
        ("OUTPUT_SCENARIOS",),
    ),
    "edge-case stops": (
        "test_edge_cases_oracle.py",
        "test_edge_cases_oracle.py",
        ("STOP_SCENARIOS",),
    ),
    "r997 side of register entries (port not run)": (
        "test_divergence_reproductions_oracle.py",
        "test_divergence_reproductions_oracle.py",
        ("REPRODUCTIONS",),
    ),
    "`run --finalreport`": (
        "test_finalreport_oracle.py",
        "test_finalreport_oracle.py",
        (
            "FAMILIES",
            "EXACT_FAMILIES",
            "RANDOM_SNP_FAMILIES",
            "MAF_FAMILIES",
            "COMMON_SNPS_FAMILIES",
        ),
    ),
}
WRITERS_MODULE = "test_writers_oracle.py"
# Oracle test modules that compare no scenario's outputs with the port: this one
# compares a fresh Perl run with the golden file.
MODULES_WITHOUT_COMPARISON = ("test_oracle.py",)
# Scenarios that an oracle test names without comparing them with r997. They get no
# stage on purpose.
NAMED_WITHOUT_COMPARISON = {
    "illumina_famT_hapmap2u": "test_library_reader_reads_the_universal_annotation_for_final_reports",
}
SHELL_METACHARACTERS = re.compile(r"[;|&<>]")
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
    tokens = SHELL_METACHARACTERS.split(command, maxsplit=1)[0].split()[1:]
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
    """The data type and chip of a scenario."""
    steps = " ".join(scenario["steps"])
    data = re.search(r"-data (\w)", steps)
    chip = re.search(r"-chip (\w+)", steps)
    parts = [DATA_TYPES[data[1]] if data else "unknown"]
    if chip:
        parts.append(f"chip {chip[1]}")
    return ", ".join(parts)


def assignments(source: str) -> dict[str, ast.expr]:
    """The module-level assignments of Python source, by name."""
    tree = ast.parse(source)
    return {
        node.targets[0].id: node.value
        for node in tree.body
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
    }


def module_names(module: str) -> dict[str, ast.expr]:
    """The module-level assignments of a file in tests/, by name."""
    return assignments((TESTS / module).read_text())


def scenario_names(module: str, names: tuple[str, ...]) -> set[str]:
    """The scenarios that the named lists of a test module hold.

    A string is a scenario. A dict contributes its keys. A call such as
    `Family("A", "illumina_famA_610", ...)` or `Case("illumina_famA_610_pophet_exact", ...)`
    contributes its positional string arguments that name a scenario in scenarios.toml.
    """
    known = {s["name"] for s in load_scenarios()}
    found: set[str] = set()
    assigned = module_names(module)
    for name in names:
        value = assigned[name]
        if isinstance(value, ast.Dict):
            nodes = list(value.keys)
        else:
            items = value.elts if isinstance(value, ast.List | ast.Tuple) else [value]
            nodes = [
                arg
                for item in items
                for arg in (item.args if isinstance(item, ast.Call) else [item])
            ]
        found |= {
            n.value for n in nodes if isinstance(n, ast.Constant) and n.value in known
        }
    return found


def writer_programs(source: str) -> dict[str, tuple[str, ...]]:
    """The programs each scenario of `WRITER_PROGRAMS` in the writer tests writes.

    A value is a tuple of program names or the name of a top-level tuple such as
    `BOTH`. Any other value raises an error, so the table never guesses.
    """
    assigned = assignments(source)
    table = assigned["WRITER_PROGRAMS"]
    if not isinstance(table, ast.Dict):
        raise TypeError("WRITER_PROGRAMS is not a dict literal")
    programs = {}
    for key, value in zip(table.keys, table.values, strict=True):
        if isinstance(value, ast.Name) and value.id in assigned:
            value = assigned[value.id]
        if not (
            isinstance(key, ast.Constant)
            and isinstance(value, ast.Tuple)
            and all(isinstance(e, ast.Constant) for e in value.elts)
        ):
            raise ValueError(
                f"WRITER_PROGRAMS has an entry that validation_report.py cannot read: {ast.unparse(key)}"
            )
        programs[key.value] = tuple(e.value for e in value.elts)
    return programs


def writer_label(programs: tuple[str, ...]) -> str:
    """The stage label for the programs whose files the writer tests compare."""
    names = {"merlin": "MERLIN", "plink": "PLINK"}
    return (
        " and ".join(names[p] for p in ("merlin", "plink") if p in programs) + " files"
    )


def stages_for(name: str) -> list[str]:
    """The pipeline stages whose oracle tests compare a scenario with r997."""
    writers = writer_programs((TESTS / WRITERS_MODULE).read_text())
    found = []
    for stage, (_, module, names) in SCENARIO_LISTS.items():
        if name in scenario_names(module, names):
            found.append(stage)
        if stage == "marker selection" and name in writers:
            found.append(writer_label(writers[name]))
    return found


def oracle_modules() -> list[str]:
    """The oracle test modules in tests/, by file name."""
    return sorted(p.name for p in TESTS.glob("*_oracle.py"))


def coverage_problems(
    stages: dict[str, list[str]], sources: dict[str, str]
) -> list[str]:
    """Reasons the table could claim less than the oracle tests compare.

    `sources` maps each oracle test module to its text. A module that is in neither
    `SCENARIO_LISTS` nor `MODULES_WITHOUT_COMPARISON` is a problem, and so is a scenario
    with no stage that a module names, or whose prefix it builds names from.
    """
    fix = "add the module's scenario list to SCENARIO_LISTS in scripts/validation_report.py"
    listed = {tests for tests, _, _ in SCENARIO_LISTS.values()} | {WRITERS_MODULE}
    problems = [
        f"{module} is an oracle test module with no entry in SCENARIO_LISTS: {fix}"
        for module in sources
        if module not in listed and module not in MODULES_WITHOUT_COMPARISON
    ]
    for name, found in stages.items():
        if found or name in NAMED_WITHOUT_COMPARISON:
            continue
        prefix = re.escape(name.split("_")[0] + "_")
        named = re.compile(rf'["\']{re.escape(name)}["\']|\bf["\']{prefix}[^"\']*\{{')
        problems += [
            f"{module} names or builds the scenario {name}, which has no stage: {fix}"
            for module, text in sources.items()
            if named.search(text)
        ]
    return problems


def result_for(name: str, stages: list[str]) -> str:
    """What the repository proves for a scenario, no more than its tests check."""
    if not stages:
        return "Perl output pinned by the golden file only, no test compares the port"
    if "r997 side of register entries (port not run)" in stages:
        return "Shows what the register says r997 does; the port is not run"
    if "edge-case stops" in stages:
        return "Where r997 stops or does nothing, the port's stop is checked, apart from documented divergences"
    if name.endswith("_exact") and "`run --finalreport`" in stages:
        return "Whole run byte for byte, apart from documented divergences"
    return "Compared stage by stage, apart from documented divergences"


def render() -> str:
    """The generated section, from the introduction to the last pinned version."""
    golden = load_golden()
    scenarios = load_scenarios()
    stages_by_name = {s["name"]: stages_for(s["name"]) for s in scenarios}
    sources = {m: (TESTS / m).read_text() for m in oracle_modules()}
    if problems := coverage_problems(stages_by_name, sources):
        raise ValueError("\n".join(problems))
    rows = []
    for scenario in scenarios:
        name = scenario["name"]
        stages = stages_by_name[name]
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
    try:
        updated = splice(page, section())
    except ValueError as error:
        sys.exit(str(error))
    if args.check:
        if updated != page:
            sys.exit(f"{PAGE.relative_to(ROOT)} is stale. Run: {REGENERATE}")
        return
    PAGE.write_text(updated)


if __name__ == "__main__":
    main()
