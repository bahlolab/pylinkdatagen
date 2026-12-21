"""Fetch the annotation files of a GitHub release into the cache."""

import hashlib
import http.client
import os
import re
import shutil
import tempfile
import urllib.error
import urllib.request
from http.client import HTTPResponse
from importlib.metadata import version
from pathlib import Path

from pylinkdatagen.errors import InputError

RELEASE_ANNOTATIONS = (
    "grch37_1kg_p3_decode2019",
    "grch37_gsa_v1-v4_1kg_p3_decode2019",
    "grch38_1kg30x_decode2019",
    "grch38_gsa_v1-v4_1kg30x_decode2019",
)
SUFFIX = ".tsv.gz"
RELEASE_URL = "https://github.com/bahlolab/pylinkdatagen/releases/download"
CHUNK = 1 << 20
TIMEOUT = 60


def cache_dir() -> Path:
    """The root cache directory, `$PYLINKDATAGEN_CACHE` or `~/.cache/pylinkdatagen`."""
    default = Path.home() / ".cache" / "pylinkdatagen"
    return Path(os.environ.get("PYLINKDATAGEN_CACHE", default))


def installed_release_tag() -> str:
    """The release tag of the installed version, or an error if it is not X.Y.Z."""
    installed = version("pylinkdatagen")
    if not re.fullmatch(r"\d+\.\d+\.\d+", installed):
        raise InputError(
            f"The installed version {installed} is not of the form 1.2.3, so it names no "
            "release. Give a published release with --release, for example --release v0.3.0."
        )
    return f"v{installed}"


def check_tag(tag: str) -> str:
    """The release tag, or an error if it is not of the form v1.2.3."""
    if not re.fullmatch(r"v\d+\.\d+\.\d+", tag):
        raise InputError(
            f"The release '{tag}' is not a release tag. Use a tag such as v0.3.0."
        )
    return tag


def annotation_file(name: str) -> str:
    """The file name of a release annotation, from its name with or without `.tsv.gz`."""
    stem = name.removesuffix(SUFFIX)
    if stem not in RELEASE_ANNOTATIONS:
        raise InputError(
            f"Unknown annotation '{name}'. The release annotations are: "
            + ", ".join(RELEASE_ANNOTATIONS)
            + "."
        )
    return stem + SUFFIX


def asset_url(tag: str, file_name: str) -> str:
    """The URL of a release asset."""
    return f"{RELEASE_URL}/{tag}/{file_name}"


class NotFoundError(InputError):
    """The server answered 404."""


def open_url(url: str) -> HTTPResponse:
    """Open a URL, turning a failure into an InputError that names the URL."""
    try:
        return urllib.request.urlopen(url, timeout=TIMEOUT)
    except urllib.error.HTTPError as error:
        if error.code == 404:
            raise NotFoundError(
                f"Cannot download {url}: the server answered 404 Not Found. "
                "Check the release tag and that the release holds this file."
            ) from error
        raise InputError(
            f"Cannot download {url}: the server answered {error.code} {error.reason}. "
            "Check the release tag and that the release holds this file."
        ) from error
    except (urllib.error.URLError, OSError) as error:
        raise InputError(f"Cannot download {url}: {error}.") from error


def download_text(url: str) -> str:
    """The text of a small file at a URL, turning a failure while reading into an
    InputError."""
    try:
        with open_url(url) as response:
            return response.read().decode("ascii", errors="replace")
    except (OSError, http.client.HTTPException) as error:
        raise InputError(f"Cannot download {url}: {error}.") from error


def parse_sha256(text: str, source: str) -> str:
    """The SHA-256 at the start of a `.sha256` file (`<hex>  <name>`)."""
    fields = text.split()
    if not fields or not re.fullmatch(r"[0-9a-fA-F]{64}", fields[0]):
        raise InputError(f"{source} does not start with a SHA-256 checksum.")
    return fields[0].lower()


def cached_annotation(target: Path, checksum: Path) -> bool:
    """Whether the cache holds the file and it matches its cached `.sha256` file."""
    if not (target.exists() and checksum.exists()):
        return False
    try:
        expected = parse_sha256(checksum.read_text(), str(checksum))
    except (InputError, OSError, UnicodeDecodeError):
        return False
    try:
        return file_sha256(target) == expected
    except OSError:
        return False


def file_sha256(path: Path) -> str:
    """The SHA-256 of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


def download_file(url: str, partial: Path) -> None:
    """Write a URL to a file, turning a failure while reading into an InputError."""
    try:
        with open_url(url) as response, partial.open("wb") as handle:
            shutil.copyfileobj(response, handle, CHUNK)
            expected = response.headers.get("Content-Length")
            if expected is not None and handle.tell() != int(expected):
                raise http.client.IncompleteRead(b"", int(expected) - handle.tell())
    except (OSError, http.client.HTTPException) as error:
        raise InputError(f"Cannot download {url}: {error}.") from error


def make_readable_as_created(path: Path) -> None:
    """Give a temporary file the mode that a new file gets, as `mkstemp` makes it 0600."""
    umask = os.umask(0)
    os.umask(umask)
    path.chmod(0o666 & ~umask)


def write_text_atomically(path: Path, text: str) -> None:
    """Write a file so that a reader sees the old or the new text, never a part."""
    handle, name = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".")
    try:
        with os.fdopen(handle, "w") as stream:
            stream.write(text)
        make_readable_as_created(Path(name))
        os.replace(name, path)
    finally:
        Path(name).unlink(missing_ok=True)


def fetch_annotation(name: str, tag: str, from_installed: bool = False) -> Path:
    """The cached path of a release annotation, downloaded and verified if needed.

    A cached file that matches its cached `.sha256` file is used without the network,
    so a compute node without internet access can reuse it. Each process downloads to
    its own temporary file and renames it into place, so processes that fetch the
    same file at once do not damage each other's download. `from_installed` says that
    the tag comes from the installed version, which a 404 then names in its message.
    """
    file_name = annotation_file(name)
    tag = check_tag(tag)
    target = cache_dir() / "annotations" / tag / file_name
    checksum = target.with_name(file_name + ".sha256")
    if cached_annotation(target, checksum):
        return target
    try:
        store_release_file(file_name, tag, target, checksum)
    except NotFoundError as error:
        if not from_installed:
            raise
        raise InputError(
            f"The release {tag} of the installed version is not published, or it "
            "does not hold this file. Give a published release with --release, "
            "for example the one before."
        ) from error
    except OSError as error:
        raise InputError(
            f"Cannot write to the cache folder {target.parent}: {error}. "
            "$PYLINKDATAGEN_CACHE sets the cache folder."
        ) from error
    return target


def store_release_file(file_name: str, tag: str, target: Path, checksum: Path) -> None:
    """Download a release file into the cache, check it and write its checksum file."""
    checksum_url = asset_url(tag, file_name + ".sha256")
    expected = parse_sha256(download_text(checksum_url), checksum_url)
    target.parent.mkdir(parents=True, exist_ok=True)
    handle, partial_name = tempfile.mkstemp(
        dir=target.parent, prefix=file_name + ".", suffix=".part"
    )
    os.close(handle)
    partial = Path(partial_name)
    try:
        download_file(asset_url(tag, file_name), partial)
        actual = file_sha256(partial)
        if actual != expected:
            raise InputError(
                f"The SHA-256 of {file_name} from release {tag} is {actual}, but "
                f"the release lists {expected}. The download was removed. Run the "
                "command again, and report the problem if it repeats."
            )
        make_readable_as_created(partial)
        os.replace(partial, target)
        write_text_atomically(checksum, f"{expected}  {file_name}\n")
    finally:
        partial.unlink(missing_ok=True)
