"""Tests of `linkdatagen annot fetch`, against a local HTTP server."""

import hashlib
import os
import threading
from collections.abc import Iterator
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Self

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

    def do_GET(self) -> None:
        root = Path(self.directory)
        if self.path.endswith(".tsv.gz") and (root / "TRUNCATE").exists():
            self.send_response(200)
            self.send_header("Content-Length", "1000")
            self.end_headers()
            self.wfile.write(b"short")
            self.close_connection = True
            return
        super().do_GET()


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


def test_fetch_of_a_version_that_is_not_x_y_z_needs_release(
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
    target = tmp_path / "annot.tsv.gz"

    # Act
    result = runner.invoke(
        cli.app, ["annot", "fetch", NAME, "--release", TAG, "--out", str(target)]
    )

    # Assert
    assert result.exit_code == 0, result.output
    assert result.output.splitlines()[-1] == str(target)
    assert target.read_bytes() == CONTENT


def test_fetch_turns_a_cut_download_into_an_input_error(
    server: Path, tmp_path: Path
) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)
    (server / "TRUNCATE").write_text("")

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])

    # Assert
    folder = tmp_path / "cache" / "annotations" / TAG
    assert isinstance(result.exception, InputError)
    assert "Cannot download" in str(result.exception)
    assert list(folder.iterdir()) == []


class StalledResponse:
    """A response whose body times out, as a stalled connection does."""

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *args: object) -> None:
        pass

    def read(self) -> bytes:
        raise TimeoutError("timed out")


def test_fetch_turns_a_stalled_checksum_read_into_an_input_error(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path / "cache"))
    monkeypatch.setattr(release, "open_url", lambda url: StalledResponse())

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])

    # Assert
    assert isinstance(result.exception, InputError)
    assert "Cannot download" in str(result.exception)


def test_fetch_uses_a_separate_temporary_file_for_each_process(
    server: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)
    names: list[str] = []
    real = release.download_file

    def record(url: str, partial_path: Path) -> None:
        names.append(partial_path.name)
        real(url, partial_path)

    monkeypatch.setattr(release, "download_file", record)

    # Act
    release.fetch_annotation(NAME, TAG)
    (tmp_path / "cache" / "annotations" / TAG / f"{NAME}.tsv.gz").unlink()
    release.fetch_annotation(NAME, TAG)

    # Assert
    assert len(set(names)) == 2
    assert all(n != f"{NAME}.tsv.gz.part" for n in names)


def test_fetch_downloads_again_when_the_cached_checksum_file_is_damaged(
    server: Path, tmp_path: Path
) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)
    runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])
    folder = tmp_path / "cache" / "annotations" / TAG
    (folder / f"{NAME}.tsv.gz.sha256").write_text("garbled")

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])

    # Assert
    assert result.exit_code == 0, result.output
    text = (folder / f"{NAME}.tsv.gz.sha256").read_text()
    assert text.startswith(hashlib.sha256(CONTENT).hexdigest())


@pytest.mark.parametrize("tag", ["../x", "v1.2", "latest", "v1.2.3/../../a"])
def test_fetch_stops_on_a_release_that_is_not_a_tag(tag: str) -> None:
    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", tag])

    # Assert
    assert isinstance(result.exception, InputError)
    assert "not a release tag" in str(result.exception)


def test_fetch_makes_cached_files_readable_like_new_files(
    server: Path, tmp_path: Path
) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)
    umask = os.umask(0o022)
    try:
        # Act
        release.fetch_annotation(NAME, TAG)
    finally:
        os.umask(umask)

    # Assert
    folder = tmp_path / "cache" / "annotations" / TAG
    for path in folder.iterdir():
        assert path.stat().st_mode & 0o777 == 0o644


def test_cached_annotation_is_a_miss_when_the_file_cannot_be_read(
    tmp_path: Path,
) -> None:
    # Arrange
    target = tmp_path / "a.tsv.gz"
    target.write_bytes(CONTENT)
    checksum = tmp_path / "a.tsv.gz.sha256"
    checksum.write_text(hashlib.sha256(CONTENT).hexdigest() + "  a.tsv.gz\n")
    target.chmod(0)

    # Act
    try:
        hit = release.cached_annotation(target, checksum)
    finally:
        target.chmod(0o644)

    # Assert
    assert hit is False or os.geteuid() == 0


def test_fetch_out_naming_the_cached_file_prints_it(
    server: Path, tmp_path: Path
) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)
    cached = tmp_path / "cache" / "annotations" / TAG / f"{NAME}.tsv.gz"
    runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])

    # Act
    result = runner.invoke(
        cli.app, ["annot", "fetch", NAME, "--release", TAG, "--out", str(cached)]
    )

    # Assert
    assert result.exit_code == 0, result.output
    assert result.output.splitlines()[-1] == str(cached)
    assert cached.read_bytes() == CONTENT


def test_fetch_out_in_a_missing_folder_stops_before_downloading(
    tmp_path: Path,
) -> None:
    # Arrange
    target = tmp_path / "missing" / "annot.tsv.gz"

    # Act
    result = runner.invoke(
        cli.app, ["annot", "fetch", NAME, "--release", TAG, "--out", str(target)]
    )

    # Assert
    assert result.exit_code == 2
    assert "--out" in result.output


def test_fetch_out_that_cannot_be_written_is_a_usage_error(
    server: Path, tmp_path: Path
) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)
    folder = tmp_path / "ro"
    folder.mkdir()
    target = folder / "annot.tsv.gz"
    target.write_bytes(b"old")
    target.chmod(0o444)

    # Act
    result = runner.invoke(
        cli.app, ["annot", "fetch", NAME, "--release", TAG, "--out", str(target)]
    )

    # Assert
    assert result.exit_code == 2 or os.geteuid() == 0
    assert "--out" in result.output or os.geteuid() == 0


def test_fetch_names_the_installed_release_when_it_is_not_published(
    server: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setattr(release, "version", lambda _name: "9.9.9")

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME])

    # Assert
    assert isinstance(result.exception, InputError)
    assert "v9.9.9" in str(result.exception)
    assert "not published" in str(result.exception)
    assert "--release" in str(result.exception)


def test_fetch_stops_with_a_message_when_the_cache_cannot_be_written(
    server: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    write_release(server, CONTENT, CONTENT)
    blocker = tmp_path / "blocker"
    blocker.write_text("a file, not a folder")
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(blocker))

    # Act
    result = runner.invoke(cli.app, ["annot", "fetch", NAME, "--release", TAG])

    # Assert
    assert isinstance(result.exception, InputError)
    assert "PYLINKDATAGEN_CACHE" in str(result.exception)
    assert str(blocker) in str(result.exception)
