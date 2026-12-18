"""docs/annotation-format.md names every column and header line that the code knows."""

from pathlib import Path

import pytest

from pylinkdatagen.annot.legacy import header_lines
from pylinkdatagen.annot.manifest import MANIFEST_KEYS
from pylinkdatagen.io.annotation import UNIVERSAL_COLUMNS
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

FORMAT_PAGE = Path(__file__).parents[1] / "docs" / "annotation-format.md"


def builder_header_keys(tmp_path: Path) -> set[str]:
    """Every `##` key the builders write: build, legacy conversion and manifest."""
    info = BuildInfo("GRCh38", "panel", "map", "freq", "tool", panel_filter="filter")
    keys = set(metadata(info, ["POP"]))
    keys |= set(
        header_lines(
            tmp_path / "annot.txt", sha256="0", keep_ambiguous=True, no_rs_id=0
        )
    )
    keys |= set(MANIFEST_KEYS)
    keys.add(MAGIC.removeprefix("##").removesuffix("="))
    return keys


def test_page_names_every_column_of_the_reader() -> None:
    # Arrange
    page = FORMAT_PAGE.read_text()
    columns = {
        *COLUMNS,
        *SEX_MAP_COLUMNS,
        *REQUIRED_COLUMNS,
        *LEGACY_ONLY_COLUMNS,
        *UNIVERSAL_COLUMNS,
        *HAPMAP_POPULATIONS,
    }

    # Act
    missing = sorted(c for c in columns if f"`{c}`" not in page)

    # Assert
    assert not missing, f"missing from docs/annotation-format.md: {missing}"


def test_page_names_every_header_line_of_the_builders(tmp_path: Path) -> None:
    # Arrange
    page = FORMAT_PAGE.read_text()

    # Act
    keys = builder_header_keys(tmp_path)
    missing = sorted(k for k in keys if f"`##{k}`" not in page)

    # Assert
    assert keys >= {"build", "panel", "panel_filter", "populations", "created"}
    assert not missing, f"missing from docs/annotation-format.md: {missing}"
