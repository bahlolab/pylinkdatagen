# /// script
# requires-python = ">=3.12"
# dependencies = ["pooch>=1.8"]
# ///
"""Download and unpack the public LINKDATAGEN test data listed in tests/oracle/datasets.toml.

Usage: uv run scripts/fetch_data.py [NAME ...]

Files land in $PYLINKDATAGEN_CACHE (default ~/.cache/pylinkdatagen): archives in
downloads/, unpacked data in data/. Checksums are verified on every run.
"""

import gzip
import os
import shutil
import sys
import tomllib
from pathlib import Path

import pooch

REGISTRY = Path(__file__).resolve().parents[1] / "tests" / "oracle" / "datasets.toml"


def cache_dir() -> Path:
    """The root cache directory for downloads, data and oracle outputs."""
    default = Path.home() / ".cache" / "pylinkdatagen"
    return Path(os.environ.get("PYLINKDATAGEN_CACHE", default))


def download(name: str, entry: dict, downloads: Path) -> Path:
    """Fetch one archive, verifying its SHA-256."""
    path = pooch.retrieve(
        url=entry["url"],
        known_hash=f"sha256:{entry['sha256']}",
        fname=Path(entry["url"]).name,
        path=downloads,
    )
    return Path(path)


def unpack(archive: Path, entry: dict, data: Path) -> None:
    """Unpack an archive (or gunzip a single file) into its destination, skipping macOS metadata."""
    dest = data / entry["dest"]
    dest.mkdir(parents=True, exist_ok=True)
    if entry.get("gunzip"):
        target = dest / archive.name.removesuffix(".gz")
        if not target.exists():
            with gzip.open(archive, "rb") as src, target.open("wb") as out:
                shutil.copyfileobj(src, out)
        return
    # Only tar archives take an extraction filter; zipfile already refuses unsafe paths.
    if archive.suffix == ".zip":
        shutil.unpack_archive(archive, dest)
    else:
        shutil.unpack_archive(archive, dest, filter="data")
    for junk in [*dest.rglob("._*"), *dest.rglob(".DS_Store")]:
        junk.unlink()


def main(names: list[str]) -> None:
    registry = tomllib.loads(REGISTRY.read_text())
    unknown = set(names) - set(registry)
    if unknown:
        sys.exit(f"unknown dataset(s): {', '.join(sorted(unknown))}")
    root = cache_dir()
    for name in names or registry:
        entry = registry[name]
        archive = download(name, entry, root / "downloads")
        unpack(archive, entry, root / "data")
        print(f"{name}: {root / 'data' / entry['dest']}")


if __name__ == "__main__":
    main(sys.argv[1:])
