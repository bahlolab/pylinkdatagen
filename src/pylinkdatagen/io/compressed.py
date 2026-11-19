"""Open input files that may be gzip or bzip2 compressed, as r997's `copen` does.

r997 picks the codec from the `.gz` or `.bz2` suffix; this module reads the first
bytes instead, so a compressed file is read whatever its name.
"""

import bz2
import gzip
import io
from collections.abc import Sequence
from pathlib import Path
from typing import Any, Literal, TextIO

import polars as pl

GZIP_MAGIC = b"\x1f\x8b"
BZIP2_MAGIC = b"BZh"

BinaryReader = gzip.GzipFile | bz2.BZ2File | io.BufferedReader
Compression = Literal["gzip", "bzip2"] | None


def compression(path: Path) -> Compression:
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
    return open_compressed(path, compression(path))


def open_compressed(path: Path, kind: Compression) -> BinaryReader:
    """Open a file whose compression, from `compression`, is already known."""
    match kind:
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


def open_source(source: Path | bytes) -> TextIO:
    """Open what `csv_source` returned as text, splitting lines on any ending."""
    if isinstance(source, bytes):
        return io.TextIOWrapper(io.BytesIO(source))
    return open_text(source)


def csv_source(path: Path) -> Path | bytes:
    """What to give `pl.read_csv`: the path of a plain file, so Polars can read it
    directly, or the decompressed bytes of a compressed one."""
    kind = compression(path)
    if kind is None:
        return path
    with open_compressed(path, kind) as handle:
        return handle.read()


def read_tsv(
    path: Path,
    *,
    separator: str = "\t",
    has_header: bool = True,
    skip_rows: int = 0,
    new_columns: Sequence[str] | None = None,
    null_values: Sequence[str] | None = None,
    **options: Any,
) -> pl.DataFrame:
    """Read a delimited text file, possibly compressed, with every column as text.

    Quotes are not special, as in r997's split-based readers; columns are cast by
    the caller, so nothing depends on schema inference.
    """
    return pl.read_csv(
        csv_source(path),
        separator=separator,
        has_header=has_header,
        skip_rows=skip_rows,
        new_columns=list(new_columns) if new_columns is not None else None,
        null_values=list(null_values) if null_values is not None else None,
        infer_schema=False,
        quote_char=None,
        **options,
    )
