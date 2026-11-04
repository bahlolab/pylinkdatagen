"""Open input files that may be gzip or bzip2 compressed, as r997's `copen` does.

r997 picks the codec from the `.gz` or `.bz2` suffix; this module reads the first
bytes instead, so a compressed file is read whatever its name.
"""

import bz2
import gzip
import io
from pathlib import Path
from typing import Literal, TextIO

GZIP_MAGIC = b"\x1f\x8b"
BZIP2_MAGIC = b"BZh"

BinaryReader = gzip.GzipFile | bz2.BZ2File | io.BufferedReader


def compression(path: Path) -> Literal["gzip", "bzip2"] | None:
    """The file's compression, from its first bytes."""
    with path.open("rb") as handle:
        magic = handle.read(3)
    if magic.startswith(GZIP_MAGIC):
        return "gzip"
    if magic.startswith(BZIP2_MAGIC):
        return "bzip2"
    return None


def open_binary(path: Path) -> BinaryReader:
    """Open a file for reading as decompressed bytes."""
    match compression(path):
        case "gzip":
            return gzip.open(path, "rb")
        case "bzip2":
            return bz2.open(path, "rb")
        case None:
            return path.open("rb")


def open_text(path: Path) -> TextIO:
    """Open a file for reading as decompressed text, splitting lines on any ending."""
    return io.TextIOWrapper(open_binary(path))


def read_text(path: Path) -> str:
    """The whole decompressed file as text."""
    with open_text(path) as handle:
        return handle.read()


def csv_source(path: Path) -> Path | bytes:
    """What to give `pl.read_csv`: the path of a plain file, so Polars can read it
    directly, or the decompressed bytes of a compressed one."""
    if compression(path) is None:
        return path
    with open_binary(path) as handle:
        return handle.read()
