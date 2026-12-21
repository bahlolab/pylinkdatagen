"""Tests of `linkdatagen annot fetch`, against a local HTTP server."""

import hashlib
import threading
from collections.abc import Iterator
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest
from typer.testing import CliRunner

from pylinkdatagen import cli
from pylinkdatagen.errors import InputError
from pylinkdatagen.resources import release

runner = CliRunner()
NAME = "grch38_1kg30x_decode2019"
TAG = "v9.9.9"
CONTENT = b"synthetic annotation\n"


class QuietHandler(SimpleHTTPRequestHandler):
    def log_message(self, format: str, *args: object) -> None:
        pass


def write_release(root: Path, content: bytes, listed: bytes) -> None:
    folder = root / TAG
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"{NAME}.tsv.gz").write_bytes(content)
    digest = hashlib.sha256(listed).hexdigest()
    (folder / f"{NAME}.tsv.gz.sha256").write_text(f"{digest}  {NAME}.tsv.gz\n")


@pytest.fixture
def server(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Iterator[Path]:
    root = tmp_path / "www"
    root.mkdir()
    handler = partial(QuietHandler, directory=str(root))
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    monkeypatch.setattr(release, "RELEASE_URL", f"http://127.0.0.1:{httpd.server_port}")
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path / "cache"))
    yield root
    httpd.shutdown()
    httpd.server_close()


def test_fetch_downloads_checks_and_prints_path(server: Path, tmp_path: Path) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])

    # Assert
    expected = tmp_path / "cache" / "annotations" / TAG / f"{NAME}.tsv.gz"
    assert result.exit_code == 0, result.output
    assert result.output.splitlines()[-1] == str(expected)
    assert expected.read_bytes() == CONTENT
    assert not expected.with_name(expected.name + ".part").exists()


def test_fetch_accepts_the_name_with_its_ending(server: Path) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)

    # Act
    result = runner.invoke(
        cli.app, ["annot", "fetch", f"{NAME}.tsv.gz", "--release", TAG]
    )

    # Assert
    assert result.exit_code == 0, result.output
    assert result.output.splitlines()[-1].endswith(f"{NAME}.tsv.gz")


def test_fetch_uses_a_cached_file_without_the_server(server: Path) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)
    runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])
    (server / TAG / f"{NAME}.tsv.gz").unlink()
    (server / TAG / f"{NAME}.tsv.gz.sha256").unlink()

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])

    # Assert
    assert result.exit_code == 0, result.output
    assert result.output.splitlines()[-1].endswith(f"{NAME}.tsv.gz")


def test_fetch_replaces_a_cached_file_with_a_wrong_checksum(
    server: Path, tmp_path: Path
) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)
    cached = tmp_path / "cache" / "annotations" / TAG / f"{NAME}.tsv.gz"
    cached.parent.mkdir(parents=True)
    cached.write_bytes(b"damaged")

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])

    # Assert
    assert result.exit_code == 0, result.output
    assert cached.read_bytes() == CONTENT


def test_fetch_stops_on_a_wrong_checksum_and_removes_the_download(
    server: Path, tmp_path: Path
) -> None:
    # Arrange
    write_release(server, b"other content\n", CONTENT)

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])

    # Assert
    folder = tmp_path / "cache" / "annotations" / TAG
    assert result.exit_code != 0
    assert isinstance(result.exception, InputError)
    assert "SHA-256" in str(result.exception)
    assert list(folder.iterdir()) == []


def test_fetch_stops_on_a_missing_release(server: Path) -> None:
    # Arrange
    server.mkdir(exist_ok=True)

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", "v0.0.0"])

    # Assert
    assert isinstance(result.exception, InputError)
    assert "404" in str(result.exception)


def test_fetch_stops_on_an_unknown_name() -> None:
    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", "grch99_nothing"])

    # Assert
    assert isinstance(result.exception, InputError)
    assert "Unknown annotation" in str(result.exception)
    assert NAME in str(result.exception)


def test_fetch_of_a_development_version_needs_release(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Arrange
    monkeypatch.setattr(release, "version", lambda _name: "0.4.0.dev3+gabc")

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME])

    # Assert
    assert isinstance(result.exception, InputError)
    assert "--release" in str(result.exception)


def test_fetch_without_a_name_lists_the_names() -> None:
    # Act
    result = runner.invoke(cli.app, ["annot", "fetch"])

    # Assert
    assert result.exit_code == 0, result.output
    assert result.output.split() == list(release.RELEASE_ANNOTATIONS)


def test_fetch_out_copies_the_file(server: Path, tmp_path: Path) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)
    target = tmp_path / "here" / "annot.tsv.gz"

    # Act
    result = runner.invoke(
        cli.app, ["annot", "fetch", NAME, "--release", TAG, "--out", str(target)]
    )

    # Assert
    assert result.exit_code == 0, result.output
    assert result.output.splitlines()[-1] == str(target)
    assert target.read_bytes() == CONTENT
