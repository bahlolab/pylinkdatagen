"""Shared fixtures."""

import os
from collections.abc import Callable
from pathlib import Path

import pytest
from hypothesis import settings
from oracle_support import SCENARIOS, ReaderRun, run_readers

from pylinkdatagen.io.genotypes import vcf as vcf_io

# The suite runs on several workers at once, so one example can be slow for reasons
# that are not in the code under test. No test fails only because it was slow.
settings.register_profile("suite", deadline=None)
settings.load_profile("suite")


def pytest_configure(config: pytest.Config) -> None:
    """Keep the CLI messages plain in every environment.

    Typer colours its messages when ``GITHUB_ACTIONS`` or ``FORCE_COLOR`` is set, and
    the colour codes split the text that the tests look for. It also wraps a message
    at 80 columns, so the length of a temporary path decides where a phrase breaks.
    Typer reads both variables once, when ``typer.rich_utils`` is first imported, and
    the first name is internal to typer. This hook runs before the tests import the
    CLI. If a later change imports that module earlier, these tests fail on GitHub.
    """
    os.environ["_TYPER_FORCE_DISABLE_TERMINAL"] = "1"
    os.environ["TERMINAL_WIDTH"] = "400"


@pytest.fixture(scope="session")
def oracle_readers(tmp_path_factory) -> Callable[[str, Path], ReaderRun]:
    """Read an oracle scenario's inputs once per session, keyed by inputs name."""
    cache: dict[str, ReaderRun] = {}

    def read(inputs: str, run: Path) -> ReaderRun:
        if inputs not in cache:
            out = tmp_path_factory.mktemp(f"{inputs}_readers")
            cache[inputs] = run_readers(SCENARIOS[inputs], run, out)
        return cache[inputs]

    return read


@pytest.fixture
def few_records_enforced(monkeypatch: pytest.MonkeyPatch) -> None:
    """Enforce the REF mismatch limit on a test's few records."""
    monkeypatch.setattr(vcf_io, "MIN_REF_COMPARED", 100)
