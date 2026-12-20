# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Prepare and check a release: version files, changelog heading and release notes.

`prepare` sets the new version in every file that `[tool.commitizen] version_files`
names (through `cz bump --files-only`), renames `## Unreleased` in CHANGELOG.md to
`## <version> (<date>)` and sets `date-released` in CITATION.cff:

  uv run scripts/release.py prepare 0.3.0 --date 2026-12-21

`check` makes sure that the files agree with a tag before a release is drafted. The
tag must be `v<version>` of pyproject.toml, CHANGELOG.md must have a heading for the
version, and CITATION.cff must give the same version and date:

  uv run scripts/release.py check --tag v0.3.0

`notes` prints the changelog section of a version, for the body of the release page:

  uv run scripts/release.py notes v0.3.0
"""

import argparse
import datetime
import re
import subprocess
import sys
import tomllib
from pathlib import Path

UNRELEASED = "## Unreleased"
HEADING = re.compile(r"^## (?P<version>\S+) \((?P<date>\d{4}-\d{2}-\d{2})\)$")


class ReleaseError(Exception):
    """A release file disagrees with the version or the tag."""


def project_version(root: Path) -> str:
    """The version in pyproject.toml."""
    with (root / "pyproject.toml").open("rb") as handle:
        return tomllib.load(handle)["project"]["version"]


def version_files(root: Path) -> list[tuple[str, str]]:
    """The `file:regex` pairs of `[tool.commitizen] version_files`."""
    with (root / "pyproject.toml").open("rb") as handle:
        entries = tomllib.load(handle)["tool"]["commitizen"]["version_files"]
    return [tuple(entry.split(":", 1)) for entry in entries]


def version_from_tag(tag: str) -> str:
    """The version of a tag `v<version>`."""
    if not tag.startswith("v") or len(tag) == 1:
        raise ReleaseError(f"tag {tag!r} is not v<version>")
    return tag[1:]


def rename_unreleased(changelog: str, version: str, date: str) -> str:
    """CHANGELOG.md text with `## Unreleased` renamed to the release heading."""
    lines = changelog.splitlines(keepends=True)
    found = [i for i, line in enumerate(lines) if line.rstrip("\n") == UNRELEASED]
    if len(found) != 1:
        raise ReleaseError(
            f"CHANGELOG.md has {len(found)} '{UNRELEASED}' headings; it must have one"
        )
    lines[found[0]] = f"## {version} ({date})\n"
    return "".join(lines)


def release_heading(changelog: str, version: str) -> tuple[int, str]:
    """The line index and the date of the heading of `version` in CHANGELOG.md."""
    for index, line in enumerate(changelog.splitlines()):
        match = HEADING.match(line)
        if match and match["version"] == version:
            return index, match["date"]
    raise ReleaseError(f"CHANGELOG.md has no '## {version} (<date>)' heading")


def release_notes(changelog: str, version: str) -> str:
    """The text under the heading of `version`, up to the next `## ` heading."""
    lines = changelog.splitlines()
    start, _ = release_heading(changelog, version)
    body: list[str] = []
    for line in lines[start + 1 :]:
        if line.startswith("## "):
            break
        body.append(line)
    return "\n".join(body).strip() + "\n"


def set_citation_date(citation: str, date: str) -> str:
    """CITATION.cff text with `date-released` set to `date`."""
    text, count = re.subn(
        r"^date-released: .*$", f"date-released: {date}", citation, flags=re.MULTILINE
    )
    if count != 1:
        raise ReleaseError("CITATION.cff must have one date-released line")
    return text


def citation_field(citation: str, name: str) -> str:
    """The value of a top-level field of CITATION.cff."""
    match = re.search(rf"^{re.escape(name)}: (.*)$", citation, flags=re.MULTILINE)
    if match is None:
        raise ReleaseError(f"CITATION.cff has no {name} line")
    return match[1].strip().strip("\"'")


def stale_version_lines(root: Path, version: str) -> list[str]:
    """`file:line` of each version line that does not name `version`."""
    stale = []
    for name, pattern in version_files(root):
        regex = re.compile(pattern)
        lines = (root / name).read_text().splitlines()
        matched = [(n, line) for n, line in enumerate(lines, 1) if regex.search(line)]
        if not matched:
            stale.append(f"{name}: no line matches {pattern!r}")
        stale += [f"{name}:{n}" for n, line in matched if version not in line]
    return stale


def check(root: Path, tag: str) -> None:
    """Stop with a message when a release file disagrees with the tag."""
    version = version_from_tag(tag)
    if project_version(root) != version:
        raise ReleaseError(
            f"tag {tag} but pyproject.toml has version {project_version(root)}"
        )
    _, date = release_heading((root / "CHANGELOG.md").read_text(), version)
    citation = (root / "CITATION.cff").read_text()
    if citation_field(citation, "version") != version:
        raise ReleaseError(f"CITATION.cff does not give version {version}")
    if citation_field(citation, "date-released") != date:
        raise ReleaseError(
            f"CITATION.cff date-released is not {date}, the date in CHANGELOG.md"
        )
    stale = stale_version_lines(root, version)
    if stale:
        raise ReleaseError(f"lines that do not name {version}: {', '.join(stale)}")


def prepare(root: Path, version: str, date: str) -> None:
    """Set the version everywhere, rename the changelog heading, set the date."""
    if not re.fullmatch(r"\d+\.\d+\.\d+", version):
        raise ReleaseError(f"version {version!r} is not <major>.<minor>.<patch>")
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", date):
        raise ReleaseError(f"date {date!r} is not YYYY-MM-DD")
    changelog = root / "CHANGELOG.md"
    citation = root / "CITATION.cff"
    # Both edits are checked before cz changes any file.
    renamed = rename_unreleased(changelog.read_text(), version, date)
    set_citation_date(citation.read_text(), date)
    subprocess.run(
        ["uv", "run", "cz", "bump", "--files-only", "--yes", version],
        cwd=root,
        check=True,
    )
    changelog.write_text(renamed)
    citation.write_text(set_citation_date(citation.read_text(), date))


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    """Command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--root", type=Path, default=Path.cwd())
    steps = parser.add_subparsers(dest="step", required=True)
    prep = steps.add_parser("prepare", help="set the version and the changelog heading")
    prep.add_argument("version")
    prep.add_argument("--date", default=datetime.date.today().isoformat())
    checking = steps.add_parser("check", help="compare the release files with a tag")
    checking.add_argument("--tag", required=True)
    notes = steps.add_parser("notes", help="print the changelog section of a tag")
    notes.add_argument("tag")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Run one step and print a one-line error when a file disagrees."""
    args = parse_args(argv)
    try:
        if args.step == "prepare":
            prepare(args.root, args.version, args.date)
        elif args.step == "check":
            check(args.root, args.tag)
            print(f"{args.tag}: the release files agree")
        else:
            changelog = (args.root / "CHANGELOG.md").read_text()
            print(release_notes(changelog, version_from_tag(args.tag)), end="")
    except ReleaseError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
