"""Open input files that may be gzip or bzip2 compressed, as r997's `copen` does.

r997 picks the codec from the `.gz` or `.bz2` suffix; this module reads the first
bytes instead, so a compressed file is read whatever its name.
"""

import bz2
import gzip
import io
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any, Literal, TextIO

import polars as pl

from pylinkdatagen.errors import InputError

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


BLOCK_BYTES = 64 * 1024 * 1024
"""About how much decompressed text `read_tsv_blocks` parses at a time."""


def first_row_width(lines: Sequence[bytes]) -> int | None:
    """The field count of the first line that is not blank, or None without one."""
    for line in lines:
        if line.strip(b"\r\n"):
            return line.count(b"\t") + 1
    return None


def read_tsv_blocks(
    path: Path,
    *,
    skip_lines: int,
    schema: Mapping[str, pl.DataType | type[pl.DataType]],
    null_values: Sequence[str],
    convert: Callable[[pl.DataFrame], pl.DataFrame],
    block_bytes: int | None = None,
) -> pl.DataFrame:
    """Read a headerless, possibly compressed TSV in blocks of lines.

    The file is decompressed as a stream and parsed `block_bytes` (default
    `BLOCK_BYTES`) at a time with the given `schema`, and `convert` turns each block
    into its final form before the next is read. Neither the whole decompressed text
    nor a frame of text for every column is ever held, which is what lets a
    genome-wide annotation fit in memory. The blocks are joined without copying them
    into one chunk.

    The first row must have one field for each column of `schema`. A later row that
    is short gets nulls in its last columns. A value that does not fit the type of
    its column stops the read with an `InputError`.
    """
    size = BLOCK_BYTES if block_bytes is None else block_bytes
    if size < 1:
        raise ValueError("block_bytes must be at least 1")
    blocks: list[pl.DataFrame] = []
    width: int | None = None
    with open_binary(path) as handle:
        for _ in range(skip_lines):
            handle.readline()
        while lines := handle.readlines(size):
            if width is None:
                width = first_row_width(lines)
                if width is not None and width != len(schema):
                    raise InputError(
                        f"{path}: the first data row has {width} columns, "
                        f"but {len(schema)} are expected"
                    )
            try:
                block = pl.read_csv(
                    b"".join(lines),
                    separator="\t",
                    has_header=False,
                    new_columns=list(schema),
                    schema=dict(schema),
                    null_values=list(null_values),
                    quote_char=None,
                    missing_columns="insert",
                )
            except pl.exceptions.ComputeError as error:
                reason = str(error).splitlines()[0]
                raise InputError(f"{path}: {reason}") from error
            blocks.append(convert(block))
    if not blocks:
        return convert(pl.DataFrame(schema=dict(schema)))
    return pl.concat(blocks, rechunk=False)
