"""Open input files that may be gzip or bzip2 compressed, as r997's `copen` does.

r997 picks the codec from the `.gz` or `.bz2` suffix; this module reads the first
bytes instead, so a compressed file is read whatever its name.
"""

import bz2
import gzip
import hashlib
import io
import zlib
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


READ_ERRORS = (EOFError, OSError, zlib.error)
"""What a read raises when a compressed file is cut short or damaged."""

PARSE_ERRORS = (
    pl.exceptions.ComputeError,
    pl.exceptions.InvalidOperationError,
    pl.exceptions.SchemaError,
)
"""What Polars raises for a value or a row that does not fit the schema."""


def wrong_width_line(lines: Sequence[bytes], width: int) -> int | None:
    """The index of the first line that is not blank and lacks `width` fields."""
    tabs = width - 1
    for index, line in enumerate(lines):
        if line.count(b"\t") != tabs and line.strip(b"\r\n"):
            return index
    return None


def read_lines(handle: BinaryReader, size: int, path: Path) -> list[bytes]:
    """The next whole lines of `handle`, about `size` bytes of them."""
    try:
        return handle.readlines(size)
    except READ_ERRORS as error:
        raise InputError(
            f"{path}: the file is cut short or damaged ({error})"
        ) from error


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

    Every row must have one field for each column of `schema`. Blank lines are
    skipped. The read stops with an `InputError` that names the file for a row with
    another field count (a file that was cut short ends with one), for a compressed
    file that ends early, and for a value that does not fit the type of its column.

    Polars has a streaming scan of its own. This function exists because that scan
    does not read bzip2 files and cannot name the line of a short row.
    """
    size = BLOCK_BYTES if block_bytes is None else block_bytes
    if size < 1:
        raise ValueError("block_bytes must be at least 1")
    blocks: list[pl.DataFrame] = []
    done = skip_lines
    with open_binary(path) as handle:
        for _ in range(skip_lines):
            handle.readline()
        while lines := read_lines(handle, size, path):
            bad = wrong_width_line(lines, len(schema))
            if bad is not None:
                raise InputError(
                    f"{path}: line {done + bad + 1} has "
                    f"{lines[bad].count(b'\t') + 1} columns, but {len(schema)} are "
                    "expected. The file may be cut short."
                )
            done += len(lines)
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
                blocks.append(convert(block))
            except PARSE_ERRORS as error:
                reason = str(error).splitlines()[0]
                raise InputError(f"{path}: {reason}") from error
    if not blocks:
        return convert(pl.DataFrame(schema=dict(schema)))
    return pl.concat(blocks, rechunk=False)


def file_sha256(path: Path) -> str:
    """The SHA-256 of a file, as hex."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()
