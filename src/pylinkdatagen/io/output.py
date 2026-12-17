"""Write output files atomically: to `<name>.part`, then renamed into place.

A run that fails part-way leaves `.part` files rather than truncated outputs.
"""

import gzip
import io
from collections.abc import Generator, Iterable
from contextlib import contextmanager
from pathlib import Path
from typing import TextIO


def part_path(path: Path) -> Path:
    return path.with_name(f"{path.name}.part")


@contextmanager
def open_text(path: Path, *, compress: bool) -> Generator[TextIO]:
    """Open for text, as gzip with no time stamp or name so checksums reproduce."""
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
    """Write each line followed by `terminator`, after an optional header line."""
    part = part_path(path)
    with open_text(part, compress=compress) as handle:
        if header is not None:
            handle.write(header + terminator)
        handle.writelines(line + terminator for line in lines)
    part.replace(path)


def write_text(path: Path, text: str, *, compress: bool = False) -> None:
    write_lines(path, [text], terminator="", compress=compress)
