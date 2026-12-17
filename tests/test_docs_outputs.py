"""docs/outputs.md names every file and run.json field that `linkdatagen run` writes."""

import json
import re
from pathlib import Path

import pytest
from test_finalreport_run import (
    OPTIONS,
    PEDIGREE,
    trio_genotypes,
    write_annotation,
    write_final_report,
)
from test_finalreport_run import run_args as finalreport_args
from test_run import make_inputs, run_args
from typer.testing import CliRunner

from pylinkdatagen.cli import app

pytestmark = pytest.mark.docs

OUTPUTS_PAGE = Path(__file__).parents[1] / "docs" / "outputs.md"

KEYED_BY_SAMPLE = {
    "callable",
    "vcf.imputed_ref_per_sample",
    "population_fit.coverage",
    "merlin_bits",
}
"""run.json objects keyed by VCF sample, by individual or by family, documented as a whole."""

GENERIC_NAMES = [
    (re.compile(r"^merlin_\d+_fam\."), "merlin_<chr>_<stem>."),
    (re.compile(r"^merlin_(genome|autosome|X)_fam\."), r"merlin_\1_<stem>."),
]
"""Rewrites from the file names the test run writes to the names the page uses."""


def generic_name(name: str) -> str:
    """A written file name with its chromosome and pedigree stem as placeholders."""
    for pattern, replacement in GENERIC_NAMES:
        name = pattern.sub(replacement, name)
    return name


def item_keys(items: list[object]) -> set[str]:
    """Keys of the objects in a run.json list, by name alone.

    The page names them in the row of the list's own field, not as dotted paths.
    Only lists that the test run fills are checked.
    """
    return {key for item in items if isinstance(item, dict) for key in item}


def field_paths(record: dict[str, object], prefix: str = "") -> set[str]:
    """Dotted paths of every field, descending into objects not keyed by sample.

    Lists of objects add the keys of their objects (see `item_keys`).
    """
    paths = set()
    for key, value in record.items():
        path = f"{prefix}{key}"
        paths.add(path)
        if isinstance(value, dict) and path not in KEYED_BY_SAMPLE:
            paths |= field_paths(value, f"{path}.")
        elif isinstance(value, list):
            paths |= item_keys(value)
    return paths


def test_outputs_page_lists_every_file_and_field(tmp_path: Path) -> None:
    # Arrange: removeGPF also writes the wiped-genotypes table, --freq the founder table.
    inputs = make_inputs(tmp_path)
    page = OUTPUTS_PAGE.read_text()

    # Act
    result = CliRunner().invoke(
        app, run_args(inputs, "--mendel", "removeGPF", "--freq")
    )
    out = inputs["out"]
    files = {generic_name(p.name) for p in out.rglob("*") if p.is_file()}
    fields = field_paths(json.loads((out / "run.json").read_text()))

    # Assert
    assert result.exit_code == 0, result.output
    undocumented = sorted(f for f in files | fields if f"`{f}`" not in page)
    assert not undocumented, f"missing from docs/outputs.md: {undocumented}"


def test_outputs_page_lists_every_field_of_a_finalreport_run(tmp_path: Path) -> None:
    # Arrange
    page = OUTPUTS_PAGE.read_text()
    reports = tmp_path / "reports"
    reports.mkdir()
    for sample, calls in trio_genotypes().items():
        write_final_report(reports / f"{sample}.FinalReport.txt", sample, calls)
    annot, ped = tmp_path / "annot.txt", tmp_path / "fam.ped"
    write_annotation(annot)
    ped.write_text(PEDIGREE)
    inputs = {"ped": ped, "annot": annot, "reports": reports, "out": tmp_path / "out"}

    # Act
    result = CliRunner().invoke(app, finalreport_args(inputs, *OPTIONS))
    fields = field_paths(json.loads((inputs["out"] / "run.json").read_text()))

    # Assert
    assert result.exit_code == 0, result.output
    undocumented = sorted(f for f in fields if f"`{f}`" not in page)
    assert not undocumented, f"missing from docs/outputs.md: {undocumented}"
