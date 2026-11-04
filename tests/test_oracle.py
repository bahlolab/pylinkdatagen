import json
import os
import tomllib
from pathlib import Path

import pytest

ORACLE = Path(__file__).parent / "oracle"
GOLDEN = json.loads((ORACLE / "golden.json").read_text())
# Tables r997 writes in Perl hash order even with the tie-break patch; compared sorted.
ORDER_INSENSITIVE = {
    "calls.brlmm",
    "selectedSNPs.txt",
    "familySpecificMendelianErrorGenotypesWiped.txt",
}
SCENARIOS = [
    s["name"]
    for s in tomllib.loads((ORACLE / "scenarios.toml").read_text())["scenario"]
]


def cached_run() -> Path:
    cache = Path(
        os.environ.get("PYLINKDATAGEN_CACHE", Path.home() / ".cache" / "pylinkdatagen")
    )
    return cache / "oracle" / GOLDEN["variant"] / f"seed{GOLDEN['seed']}"


def checksums(files: dict[str, dict]) -> dict[str, str]:
    """Each file's checksum, using the sorted-lines checksum for hash-ordered tables."""
    return {
        path: entry[
            "sha256_sorted" if Path(path).name in ORDER_INSENSITIVE else "sha256"
        ]
        for path, entry in files.items()
    }


def test_golden_covers_every_scenario():
    # Assert
    assert sorted(GOLDEN["scenarios"]) == sorted(SCENARIOS)


@pytest.mark.parametrize("name", SCENARIOS)
def test_golden_scenario_has_outputs_and_timings(name):
    # Arrange
    scenario = GOLDEN["scenarios"][name]

    # Assert
    assert scenario["files"]
    assert all(step is not None for step in scenario["steps"])


@pytest.mark.oracle
@pytest.mark.parametrize("name", SCENARIOS)
def test_regenerated_oracle_matches_golden(name):
    # Arrange
    manifest = cached_run() / name / "manifest.json"
    if not manifest.exists():
        pytest.skip(f"no oracle run at {manifest.parent}; see docs/testing.md")

    # Act
    files = json.loads(manifest.read_text())["files"]

    # Assert
    expected = GOLDEN["scenarios"][name]["files"]
    assert checksums(files) == checksums(expected)
