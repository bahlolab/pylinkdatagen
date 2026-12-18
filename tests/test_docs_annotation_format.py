"""docs/annotation-format.md lists exactly the columns and header lines of the code."""

import re
from pathlib import Path

import pytest

from pylinkdatagen.annot.legacy import header_lines
from pylinkdatagen.annot.manifest import ManifestConfig, build_from_manifest
from pylinkdatagen.io.annotation import ILLUMINA_LEGACY_COLUMNS
from pylinkdatagen.io.annotation_v2 import (
    COLUMNS,
    LEGACY_ONLY_COLUMNS,
    MAGIC,
    REQUIRED_COLUMNS,
    SEX_MAP_COLUMNS,
)
from pylinkdatagen.model import HAPMAP_POPULATIONS
from pylinkdatagen.resources.build import BuildInfo, metadata

pytestmark = pytest.mark.docs

ROOT = Path(__file__).parents[1]
FORMAT_PAGE = ROOT / "docs" / "annotation-format.md"
GSA_DATA = ROOT / "tests" / "data" / "gsa"
POPULATION_ROW = "a population name"
"""The one row of the Columns table that stands for the population columns."""


def table_rows(section: str) -> dict[str, list[str]]:
    """Rows of the table under `## section`: first cell, without backticks, to all cells."""
    text = FORMAT_PAGE.read_text()
    body = re.search(
        rf"^## {section}\n(.*?)(?=^## |\Z)", text, re.DOTALL | re.MULTILINE
    )
    assert body, f"no section {section!r} in docs/annotation-format.md"
    rows = {}
    past_header = False
    for line in body[1].splitlines():
        if not line.startswith("|"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if set(cells[0]) <= {"-"}:
            past_header = True
        elif past_header:
            rows[cells[0].strip("`")] = cells
    return rows


def header_keys_of_the_code() -> set[str]:
    """Every `##` key the builders write: build, conversion, manifest and the magic line."""
    info = BuildInfo("GRCh38", "panel", "map", "freq", "tool", panel_filter="filter")
    manifest = build_from_manifest(
        ManifestConfig(
            manifests=(GSA_DATA / "manifest.csv",),
            sites=(GSA_DATA / "sites.tsv",),
            genetic_map=GSA_DATA / "map.txt",
            build="GRCh38",
            panel="panel",
            map_name="map",
            frequencies="freq",
        )
    )
    legacy = header_lines(
        Path("annot.txt"), sha256="0", keep_ambiguous=True, no_rs_id=0
    )
    magic = MAGIC.removeprefix("##").removesuffix("=")
    return {magic, *metadata(info, ["POP"]), *legacy, *manifest.meta}


def test_header_table_matches_the_header_lines_of_the_builders() -> None:
    # Arrange
    in_code = header_keys_of_the_code()

    # Act
    in_page = {key.removeprefix("##") for key in table_rows("Header lines")}

    # Assert
    assert in_page == in_code, (
        f"only in the code: {sorted(in_code - in_page)}; "
        f"only on the page: {sorted(in_page - in_code)}"
    )


def test_column_table_matches_the_columns_of_the_reader() -> None:
    # Arrange
    in_code = {*COLUMNS, *SEX_MAP_COLUMNS, POPULATION_ROW}

    # Act
    rows = table_rows("Columns")
    required = {name for name, cells in rows.items() if cells[1] == "yes"}

    # Assert
    assert set(rows) == in_code, (
        f"only in the code: {sorted(in_code - set(rows))}; "
        f"only on the page: {sorted(set(rows) - in_code)}"
    )
    assert required == set(REQUIRED_COLUMNS)


def section_text(heading: str) -> str:
    """The text under `## heading`, up to the next `## ` heading or the end."""
    found = re.search(
        rf"^## {re.escape(heading)}\n(.*?)(?=^## |\Z)",
        FORMAT_PAGE.read_text(),
        re.DOTALL | re.MULTILINE,
    )
    assert found, f"no section {heading!r} in docs/annotation-format.md"
    return found[1]


def legacy_items() -> list[str]:
    """The numbered items of the legacy Illumina column list, in page order."""
    section = section_text("Original LINKDATAGEN annotation files")
    return re.findall(r"^\d+\. (.*)$", section, re.MULTILINE)


def test_legacy_column_list_follows_the_reader_order() -> None:
    # Arrange
    fixed = ILLUMINA_LEGACY_COLUMNS[: -len(HAPMAP_POPULATIONS)]
    items = legacy_items()

    # Act
    named = [
        re.findall(r"(?:names this column |^)`(\w+)`", item) for item in items[:-1]
    ]

    # Assert: one item for each fixed column, and the items that name a column agree.
    assert len(items) - 1 == len(fixed)
    for column, names in zip(fixed, named, strict=True):
        if names:
            assert column.lower() in {n.lower() for n in names}, (column, names)
    assert len([n for n in named if n]) >= 3


def test_legacy_populations_follow_the_reader_order() -> None:
    # Arrange
    last_item = legacy_items()[-1]

    # Act
    populations = re.findall(r"`(\w+)`", last_item)

    # Assert
    assert populations == list(HAPMAP_POPULATIONS)


def test_ignored_columns_section_names_the_legacy_only_columns() -> None:
    # Arrange
    section = section_text("The columns `snp_type`, `strand` and `topbot`")

    # Act
    missing = sorted(c for c in LEGACY_ONLY_COLUMNS if f"`{c}`" not in section)

    # Assert
    assert not missing, f"missing from the section: {missing}"
