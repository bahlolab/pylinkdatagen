"""Write output files atomically: to `<name>.part`, then renamed into place.

A run that fails part-way leaves `.part` files rather than complete-looking but
truncated outputs.
"""

import gzip
import io
from collections.abc import Generator, Iterable
from contextlib import contextmanager
from pathlib import Path
from typing import TextIO


def part_path(path: Path) -> Path:
    """Where a file is written before it is renamed into place."""
    return path.with_name(f"{path.name}.part")


@contextmanager
def open_text(path: Path, *, compress: bool) -> Generator[TextIO]:
    """Open `path` for text, as gzip if `compress`.

    The gzip header holds no time stamp and no file name, so the same text always
    gives the same bytes, and a published checksum can be reproduced.
    """
    if not compress:
        with path.open("w") as handle:
            yield handle
        return
    with (
        path.open("wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as packed,
        io.TextIOWrapper(packed, encoding="utf-8", newline="\n") as handle,
    ):
        yield handle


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
    with open_text(part, compress=compress) as handle:
        if header is not None:
            handle.write(header + terminator)
        handle.writelines(line + terminator for line in lines)
    part.replace(path)


def write_text(path: Path, text: str, *, compress: bool = False) -> None:
    """Write a string as the whole file."""
    write_lines(path, [text], terminator="", compress=compress)
