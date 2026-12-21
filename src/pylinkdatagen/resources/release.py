"""Fetch the annotation files of a GitHub release into the cache."""

import hashlib
import os
import re
import shutil
import urllib.error
import urllib.request
from importlib.metadata import version
from pathlib import Path
from typing import IO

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
    """The release tag of the installed version, or an error for a development build."""
    installed = version("pylinkdatagen")
    if not re.fullmatch(r"\d+\.\d+\.\d+", installed):
        raise InputError(
            f"The installed version {installed} is a development version and has "
            "no release. Give the release with --release, for example --release v0.3.0."
        )
    return f"v{installed}"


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


def open_url(url: str) -> IO[bytes]:
    """Open a URL, turning a failure into an InputError that names the URL."""
    try:
        return urllib.request.urlopen(url, timeout=TIMEOUT)
    except urllib.error.HTTPError as error:
        raise InputError(
            f"Cannot download {url}: the server answered {error.code} {error.reason}. "
            "Check the release tag and that the release holds this file."
        ) from error
    except (urllib.error.URLError, OSError) as error:
        raise InputError(f"Cannot download {url}: {error}.") from error


def download_text(url: str) -> str:
    """The text of a small file at a URL."""
    with open_url(url) as response:
        return response.read().decode("ascii", errors="replace")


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
    expected = parse_sha256(checksum.read_text(), str(checksum))
    return file_sha256(target) == expected


def file_sha256(path: Path) -> str:
    """The SHA-256 of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


def download_file(url: str, partial: Path) -> None:
    """Write a URL to a file."""
    with open_url(url) as response, partial.open("wb") as handle:
        shutil.copyfileobj(response, handle, CHUNK)


def fetch_annotation(name: str, tag: str) -> Path:
    """The cached path of a release annotation, downloaded and verified if needed.

    A cached file that matches its cached `.sha256` file is used without the network,
    so a compute node without internet access can reuse it.
    """
    file_name = annotation_file(name)
    target = cache_dir() / "annotations" / tag / file_name
    checksum = target.with_name(file_name + ".sha256")
    if cached_annotation(target, checksum):
        return target
    checksum_url = asset_url(tag, file_name + ".sha256")
    checksum_text = download_text(checksum_url)
    expected = parse_sha256(checksum_text, checksum_url)
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_name(target.name + ".part")
    try:
        download_file(asset_url(tag, file_name), partial)
        actual = file_sha256(partial)
        if actual != expected:
            raise InputError(
                f"The SHA-256 of {file_name} from release {tag} is {actual}, but "
                f"the release lists {expected}. The download was removed. Run the "
                "command again, and report the problem if it repeats."
            )
        partial.replace(target)
        checksum.write_text(checksum_text)
    finally:
        partial.unlink(missing_ok=True)
    return target
