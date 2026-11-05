"""Tests for chromosome names and genome builds."""

import pytest

from pylinkdatagen.chromosomes import canonical_build, pseudoautosomal_regions
from pylinkdatagen.errors import InputError


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("GRCh38", "GRCh38"),
        ("hg38", "GRCh38"),
        ("GRCh38.p14", "GRCh38"),
        ("GRCh38_full_analysis_set", "GRCh38"),
        ("hg19", "GRCh37"),
        ("hs37d5", "GRCh37"),
        ("T2T-CHM13v2.0", None),
        ("", None),
    ],
)
def test_canonical_build_resolves_aliases(name: str, expected: str | None) -> None:
    # Act
    build = canonical_build(name)

    # Assert
    assert build == expected


def test_unknown_build_has_no_pseudoautosomal_regions() -> None:
    # Act / Assert
    with pytest.raises(InputError, match="CHM13"):
        pseudoautosomal_regions("CHM13")
