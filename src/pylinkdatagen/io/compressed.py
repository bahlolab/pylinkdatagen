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
    with open_text(path) as handle:
        return handle.read()


def open_source(source: Path | bytes) -> TextIO:
    """Open what `csv_source` returned as text, splitting lines on any ending."""
    if isinstance(source, bytes):
        return io.TextIOWrapper(io.BytesIO(source))
    return open_text(source)


def csv_source(path: Path) -> Path | bytes:
    """A plain file's path for `pl.read_csv`, or a compressed one's decompressed bytes."""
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

    Quotes are not special, as in r997's split-based readers.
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


# Raised when a compressed file is cut short or damaged.
READ_ERRORS = (EOFError, OSError, zlib.error)

PARSE_ERRORS = (
    pl.exceptions.ComputeError,
    pl.exceptions.InvalidOperationError,
    pl.exceptions.SchemaError,
)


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
    """Read a headerless, possibly compressed TSV in blocks, `convert`ing each block.

    Streaming lets a genome-wide annotation fit in memory. Polars' own streaming scan
    cannot read bzip2 or name the line of a short row. A row with the wrong field
    count, a compressed file that ends early, or a value that does not fit its column
    type stops the read with an `InputError` that names the file.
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
    """The SHA-256 of the bytes on disk, not of the decompressed text."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()
