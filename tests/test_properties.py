"""Property tests: order invariance of Mendel errors, selection rules, VCF layouts.

Each property draws only synthetic data and runs at least 200 examples. The suite
profile in `conftest.py` turns the Hypothesis deadline off, so slow examples do not
flake.
"""

import tempfile
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import polars as pl
from builders import markers_from, vcf_header
from hypothesis import given, settings
from hypothesis import strategies as st

from pylinkdatagen.io.annotation import to_markers
from pylinkdatagen.io.genotypes.vcf import read_vcf
from pylinkdatagen.io.pedigree import build_pedigree
from pylinkdatagen.model import MISSING, AnnotationFormat, Genotypes, SampleMap
from pylinkdatagen.qc import mendel_errors, qc_inputs
from pylinkdatagen.selection import heterozygosity, select_markers, sort_markers

EXAMPLES = 200

# Mendel errors and sample order --------------------------------------------------

PEDIGREE_ROWS = [
    ("F1", "dad", "0", "0", "1", "1"),
    ("F1", "mum", "0", "0", "2", "1"),
    ("F1", "son", "dad", "mum", "1", "2"),
    ("F1", "dau", "dad", "mum", "2", "2"),
    ("F2", "gdad", "0", "0", "1", "1"),
    ("F2", "gmum", "0", "0", "2", "1"),
    ("F2", "gson", "gdad", "gmum", "1", "2"),
]
CHROMS = ["1", "2", "X", "Y", "MT"]


@st.composite
def mendel_cases(draw: st.DrawFn) -> tuple[list[str], np.ndarray, list[int]]:
    """Marker chromosomes, a markers-by-samples call matrix and a row permutation."""
    chroms = draw(st.lists(st.sampled_from(CHROMS), min_size=1, max_size=8))
    calls = draw(
        st.lists(
            st.lists(
                st.sampled_from([MISSING, 0, 1, 2]),
                min_size=len(PEDIGREE_ROWS),
                max_size=len(PEDIGREE_ROWS),
            ),
            min_size=len(chroms),
            max_size=len(chroms),
        )
    )
    order = draw(st.permutations(range(len(PEDIGREE_ROWS))))
    return chroms, np.array(calls, dtype=np.int8), list(order)


def errors_by_sample(
    rows: Sequence[tuple[str, ...]], calls: np.ndarray, chroms: list[str]
) -> tuple:
    """Per-marker error counts and per-sample error counts keyed by IID."""
    n = len(rows)
    markers = markers_from(
        {
            "id": [f"snp{i}" for i in range(calls.shape[0])],
            "chrom": chroms,
            "pos": list(range(1, calls.shape[0] + 1)),
        },
        AnnotationFormat.UNIVERSAL,
        "A",
    )
    pedigree = build_pedigree(
        pl.DataFrame(
            rows,
            schema=["fid", "iid", "pid", "mid", "sex", "affection"],
            orient="row",
        )
    )
    genotypes = Genotypes(
        marker_ids=markers.frame["id"],
        sample_ids=tuple((r[0], r[1]) for r in rows),
        calls=calls,
    )
    samples = SampleMap(columns=tuple(range(1, n + 1)))
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, samples))
    per_sample = {r[1]: int(c) for r, c in zip(rows, check.sample_errors, strict=True)}
    flagged = {
        r[1]: bool(f) for r, f in zip(rows, check.errors.any(axis=0), strict=True)
    }
    return check.snp_errors.tolist(), per_sample, flagged


@settings(max_examples=EXAMPLES)
@given(mendel_cases())
def test_mendel_errors_do_not_depend_on_sample_order(
    case: tuple[list[str], np.ndarray, list[int]],
) -> None:
    # Arrange
    chroms, calls, order = case
    shuffled_rows = [PEDIGREE_ROWS[i] for i in order]

    # Act
    original = errors_by_sample(PEDIGREE_ROWS, calls, chroms)
    shuffled = errors_by_sample(shuffled_rows, calls[:, order], chroms)

    # Assert
    assert shuffled == original


# Selection -----------------------------------------------------------------------


@st.composite
def selection_cases(
    draw: st.DrawFn,
) -> tuple[list[tuple[str, float, float]], float, float]:
    """`(chrom, cM, frequency)` rows, a bin size and a minimum distance."""
    rows = draw(
        st.lists(
            st.tuples(
                st.sampled_from(["1", "2", "X"]),
                st.integers(0, 300).map(lambda v: v / 100),
                st.integers(1, 99).map(lambda v: v / 100),
            ),
            min_size=1,
            max_size=40,
        )
    )
    binsize = draw(st.sampled_from([0.25, 0.5, 1.0, 2.0]))
    min_dist = draw(st.sampled_from([0.0, 0.1, 0.2, 0.5]))
    return rows, binsize, min_dist


@settings(max_examples=EXAMPLES)
@given(selection_cases())
def test_selected_markers_are_best_candidates_and_respect_minimum_distance(
    case: tuple[list[tuple[str, float, float]], float, float],
) -> None:
    # Arrange
    rows, binsize, min_dist = case
    rows = sorted(rows, key=lambda r: (r[0], r[1]))
    frame = pl.DataFrame(
        {
            "id": [f"m{i}" for i in range(len(rows))],
            "chrom": [r[0] for r in rows],
            "pos": [str(i + 1) for i in range(len(rows))],
            "cm": [str(r[1]) for r in rows],
            "allele_a": ["A"] * len(rows),
            "allele_b": ["G"] * len(rows),
            "CEU": [str(r[2]) for r in rows],
        }
    )
    ordered = sort_markers(to_markers(frame, AnnotationFormat.UNIVERSAL))
    cm = ordered.markers.frame["cm"].fill_null(0.0).to_list()
    het = heterozygosity(ordered.markers, "CEU").tolist()

    # Act
    selection = select_markers(ordered, "CEU", binsize, min_dist)

    # Assert
    last_cm: dict[int, float] = {}
    for b in selection.bins:
        previous = last_cm.get(b.chrom, 0.0)
        candidates = [
            j for j in b.rows if min_dist <= 0 or cm[j] - previous >= min_dist
        ]
        if b.chosen is None:
            assert not candidates
            continue
        assert b.chosen in candidates
        assert het[b.chosen] == max(het[j] for j in candidates)
        if b.chrom in last_cm and min_dist > 0:
            assert cm[b.chosen] - previous >= min_dist
        last_cm[b.chrom] = cm[b.chosen]


# VCF layouts ---------------------------------------------------------------------

SAMPLES = ["S1", "S2", "S3"]
GT = ["0/0", "0/1", "1/1", "./.", "0|1", "1"]
CELL = st.tuples(st.sampled_from(GT), st.integers(0, 40), st.integers(0, 99))
RECORD = st.tuples(st.sampled_from(["PASS", "LowQual"]), st.tuples(CELL, CELL, CELL))


def record_line(index: int, filt: str, cells: tuple, only: int | None = None) -> str:
    chosen = cells if only is None else (cells[only],)
    fields = [f"{gt}:{dp}:{gq}" for gt, dp, gq in chosen]
    return "\t".join(
        ["chr1", str(100 + index * 10), ".", "G", "A", "50", filt, ".", "GT:DP:GQ"]
        + fields
    )


@settings(max_examples=EXAMPLES)
@given(st.lists(RECORD, min_size=1, max_size=8))
def test_one_multi_sample_vcf_equals_one_file_per_sample(
    records: list[tuple[str, tuple]],
) -> None:
    # Arrange
    n = len(records)
    markers = markers_from(
        {
            "id": [f"1:{100 + i * 10}:G:A" for i in range(n)],
            "chrom": ["1"] * n,
            "pos": [100 + i * 10 for i in range(n)],
            "ref": ["G"] * n,
            "alt": ["A"] * n,
            "allele_a": ["A"] * n,
            "allele_b": ["G"] * n,
        }
    )
    ids = tuple(("F", s) for s in SAMPLES)
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        joint = root / "joint.vcf"
        joint.write_text(
            vcf_header(SAMPLES, extra=())
            + "\n".join(record_line(i, f, c) for i, (f, c) in enumerate(records))
            + "\n"
        )
        singles = []
        for k, name in enumerate(SAMPLES):
            path = root / f"{name}.vcf"
            path.write_text(
                vcf_header([name], extra=())
                + "\n".join(
                    record_line(i, f, c, only=k) for i, (f, c) in enumerate(records)
                )
                + "\n"
            )
            singles.append(path)

        # Act
        together, _ = read_vcf([joint], markers, SAMPLES, ids)
        apart, _ = read_vcf(singles, markers, SAMPLES, ids)

    # Assert
    np.testing.assert_array_equal(together.calls, apart.calls)
