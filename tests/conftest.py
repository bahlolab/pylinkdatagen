"""Shared fixtures."""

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
