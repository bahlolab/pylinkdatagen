"""Write output files atomically: to `<name>.part`, then renamed into place.

A run that fails part-way leaves `.part` files rather than complete-looking but
truncated outputs.
"""

import gzip
from collections.abc import Iterable
from pathlib import Path


def part_path(path: Path) -> Path:
    """Where a file is written before it is renamed into place."""
    return path.with_name(f"{path.name}.part")


def write_lines(
    path: Path,
    lines: Iterable[str],
    *,
    header: str | None = None,
    terminator: str = "\n",
    compress: bool = False,
) -> None:
    """Write each line followed by `terminator`, after an optional header line.

    With `terminator=""` lines are written as given. `compress` writes gzip.
    """
    part = part_path(path)
    with gzip.open(part, "wt") if compress else part.open("w") as handle:
        if header is not None:
            handle.write(header + terminator)
        handle.writelines(line + terminator for line in lines)
    part.replace(path)


def write_text(path: Path, text: str, *, compress: bool = False) -> None:
    """Write a string as the whole file."""
    write_lines(path, [text], terminator="", compress=compress)
