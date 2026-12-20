"""Tests for scripts/release.py: version files, changelog heading and release notes."""

from pathlib import Path

import pytest
import release

CHANGELOG = """# Changelog

Intro text.

## Unreleased

### Fixed

- A fix (#3).

## 0.1.0 (2026-01-02)

### Added

- The first release (#1).
"""

PYPROJECT = """[project]
name = "demo"
version = "{version}"

[tool.commitizen]
version_files = [
    "CITATION.cff:^version",
    "README.md:pkg@v",
]
"""


def write_project(
    root: Path, version: str, citation_version: str, date: str, readme_tag: str
) -> Path:
    (root / "pyproject.toml").write_text(PYPROJECT.format(version=version))
    (root / "CITATION.cff").write_text(
        f"cff-version: 1.2.0\nversion: {citation_version}\ndate-released: {date}\n"
    )
    (root / "README.md").write_text(f"Install `pkg@v{readme_tag}`.\n")
    (root / "CHANGELOG.md").write_text(
        CHANGELOG.replace("## Unreleased", "## 0.2.0 (2026-02-03)")
    )
    return root


def test_rename_unreleased_gives_the_release_heading() -> None:
    # Act
    text = release.rename_unreleased(CHANGELOG, "0.2.0", "2026-02-03")

    # Assert
    assert "## 0.2.0 (2026-02-03)\n\n### Fixed" in text
    assert "Unreleased" not in text


def test_rename_unreleased_stops_without_the_heading() -> None:
    # Arrange
    text = CHANGELOG.replace("## Unreleased", "## 0.2.0 (2026-02-03)")

    # Act and Assert
    with pytest.raises(release.ReleaseError, match="0 '## Unreleased' headings"):
        release.rename_unreleased(text, "0.3.0", "2026-03-04")


def test_release_notes_hold_the_section_of_the_version_only() -> None:
    # Arrange
    text = release.rename_unreleased(CHANGELOG, "0.2.0", "2026-02-03")

    # Act
    notes = release.release_notes(text, "0.2.0")

    # Assert
    assert notes == "### Fixed\n\n- A fix (#3).\n"


def test_release_notes_stop_for_a_version_with_no_heading() -> None:
    # Act and Assert
    with pytest.raises(release.ReleaseError, match="no '## 0.9.0"):
        release.release_notes(CHANGELOG, "0.9.0")


def test_set_citation_date_replaces_the_date() -> None:
    # Act
    text = release.set_citation_date(
        "version: 1\ndate-released: 2026-01-02\n", "2026-02-03"
    )

    # Assert
    assert text == "version: 1\ndate-released: 2026-02-03\n"


def test_check_passes_when_every_file_names_the_tag(tmp_path: Path) -> None:
    # Arrange
    root = write_project(tmp_path, "0.2.0", "0.2.0", "2026-02-03", "0.2.0")

    # Act and Assert
    release.check(root, "v0.2.0")


@pytest.mark.parametrize(
    ("version", "citation_version", "date", "readme_tag", "message"),
    [
        ("0.1.0", "0.2.0", "2026-02-03", "0.2.0", "pyproject.toml has version 0.1.0"),
        ("0.2.0", "0.1.0", "2026-02-03", "0.2.0", "CITATION.cff does not give"),
        ("0.2.0", "0.2.0", "2026-01-01", "0.2.0", "date-released is not 2026-02-03"),
        ("0.2.0", "0.2.0", "2026-02-03", "0.1.0", "README.md:1"),
    ],
)
def test_check_names_the_file_that_disagrees(
    tmp_path: Path,
    version: str,
    citation_version: str,
    date: str,
    readme_tag: str,
    message: str,
) -> None:
    # Arrange
    root = write_project(tmp_path, version, citation_version, date, readme_tag)

    # Act and Assert
    with pytest.raises(release.ReleaseError, match=message):
        release.check(root, "v0.2.0")


def test_check_stops_on_a_tag_without_v() -> None:
    # Act and Assert
    with pytest.raises(release.ReleaseError, match="is not v<version>"):
        release.version_from_tag("0.2.0")


def test_the_version_lines_of_the_repository_name_its_version() -> None:
    # Arrange
    root = Path(__file__).resolve().parents[1]

    # Act
    stale = release.stale_version_lines(root, release.project_version(root))

    # Assert
    assert stale == []


@pytest.mark.parametrize(
    ("version", "date"), [("0.3", "2026-02-03"), ("0.3.0", "3 Feb")]
)
def test_prepare_stops_on_a_bad_version_or_date_before_it_edits(
    tmp_path: Path, version: str, date: str
) -> None:
    # Arrange
    root = write_project(tmp_path, "0.2.0", "0.2.0", "2026-02-03", "0.2.0")
    before = {p.name: p.read_text() for p in root.iterdir()}

    # Act
    with pytest.raises(release.ReleaseError, match="is not"):
        release.prepare(root, version, date)

    # Assert
    assert {p.name: p.read_text() for p in root.iterdir()} == before
