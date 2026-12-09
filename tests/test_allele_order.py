"""Property test: a site's ALT allele survives from the VCF to MERLIN and PLINK files.

Each example builds a sites table with drawn REF and ALT bases (in either
alphabetical order) and ALT frequencies, runs it through the annotation builder,
writes a VCF of drawn genotypes for a small family and runs `linkdatagen run`. The
printed genotypes, read back through the annotation's allele A and allele B, must
carry as many ALT alleles as the VCF calls, and the MERLIN frequency of the ALT
allele must match the sites table.
"""

import tempfile
from dataclasses import dataclass
from pathlib import Path

import polars as pl
from builders import vcf_header
from hypothesis import HealthCheck, assume, given, settings
from hypothesis import strategies as st
from typer.testing import CliRunner

from pylinkdatagen.cli import app
from pylinkdatagen.io.annotation_v2 import read_annotation_v2
from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation

PEDIGREE = "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 1 2\nF C2 P1 P2 2 2\n"
SAMPLES = ("P1", "P2", "C1", "C2")
SPACING = 10_000
FREQ_TOLERANCE = 0.0015
"""Two `%.3f` roundings in `.freq` plus the six-decimal annotation rounding."""

GENOTYPES = {"0/0": 0, "0/1": 1, "1/0": 1, "0|1": 1, "1/1": 2, "1|1": 2, "./.": None}
"""VCF genotype text and its number of ALT alleles; `None` is a missing call."""

PAIRS = [(ref, alt) for ref in "ACGT" for alt in "ACGT" if ref != alt]

frequencies = st.one_of(
    st.sampled_from([0.0, 1e-6, 0.0004, 0.5, 0.9996, 1 - 1e-6, 1.0]),
    st.floats(min_value=0.0, max_value=1.0, allow_nan=False),
)


@dataclass(frozen=True)
class Site:
    """One drawn site: alleles, ALT frequency and the VCF genotype of each sample."""

    ref: str
    alt: str
    alt_freq: float
    genotypes: tuple[str, ...]


@st.composite
def drawn_sites(draw: st.DrawFn) -> list[Site]:
    """Sites with REF and ALT drawn as an ordered pair of distinct bases.

    At least one call is made, since `linkdatagen run` stops when no site has one.
    """
    n = draw(st.integers(min_value=1, max_value=8))
    sites = [
        Site(
            *draw(st.sampled_from(PAIRS)),
            draw(frequencies),
            draw(st.tuples(*[st.sampled_from(sorted(GENOTYPES))] * len(SAMPLES))),
        )
        for _ in range(n)
    ]
    assume(any(has_call(s) for s in sites))
    return sites


def has_call(site: Site) -> bool:
    """Whether any sample has a called genotype at the site."""
    return any(GENOTYPES[gt] is not None for gt in site.genotypes)


def site_table(sites: list[Site]) -> pl.DataFrame:
    """A chromosome 1 sites table with one population, `ALL`."""
    return pl.DataFrame(
        {
            "chrom": ["chr1"] * len(sites),
            "pos": [SPACING * (i + 1) for i in range(len(sites))],
            "id": ["."] * len(sites),
            "ref": [s.ref for s in sites],
            "alt": [s.alt for s in sites],
            "ALL": [s.alt_freq for s in sites],
        }
    )


def genetic_map() -> pl.DataFrame:
    """A linear map of 1 cM per 10 kb on chromosome 1."""
    return pl.DataFrame(
        {"chrom": ["1", "1"], "pos": [0, 1_000_000], "cm": [0.0, 100.0]}
    )


def write_vcf(path: Path, sites: list[Site]) -> None:
    """A VCF of the drawn genotypes, every call passing the depth and quality filters."""
    header = vcf_header(SAMPLES, contigs=(("chr1", 248_956_422),))
    records = [
        f"chr1\t{SPACING * (i + 1)}\t.\t{s.ref}\t{s.alt}\t50\tPASS\t.\tGT:DP:GQ\t"
        + "\t".join(f"{gt}:30:99" for gt in s.genotypes)
        for i, s in enumerate(sites)
    ]
    path.write_text(header + "\n".join(records) + "\n")


def run_linkdatagen(directory: Path, sites: list[Site]) -> Path:
    """Build the annotation, write the inputs and run; return the output directory."""
    annot = directory / "annot.tsv.gz"
    info = BuildInfo("GRCh38", "test", "test", "test", "test")
    write_annotation(annot, build_annotation(site_table(sites), genetic_map()), info)
    write_vcf(directory / "family.vcf", sites)
    (directory / "fam.ped").write_text(PEDIGREE)
    out = directory / "out"
    args = [
        "run",
        "--ped", str(directory / "fam.ped"),
        "--vcf", str(directory / "family.vcf"),
        "--annot", str(annot),
        "--pop", "ALL",
        "--out", str(out),
        "--binsize", "0",
        "--mendel", "keep",
    ]  # fmt: skip
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    return out


def merlin_markers(out: Path) -> list[str]:
    """Marker names in `.map` order for chromosome 1."""
    lines = (out / "merlin" / "merlin_1_fam.map").read_text().splitlines()[1:]
    return [line.split("\t")[1] for line in lines]


def merlin_frequencies(out: Path) -> dict[str, tuple[float, float]]:
    """Allele 1 and allele 2 frequencies by marker name from the `.freq` file."""
    lines = (out / "merlin" / "merlin_1_fam.freq").read_text().splitlines()
    freqs = {}
    for m_line, f_line in zip(lines[::2], lines[1::2], strict=True):
        _, p, q = f_line.split()
        freqs[m_line.split()[1]] = (float(p), float(q))
    return freqs


def merlin_calls(out: Path, n_markers: int) -> dict[str, list[tuple[str, str]]]:
    """Allele-code pairs per individual from the chromosome 1 `.ped` file."""
    calls = {}
    for line in (out / "merlin" / "merlin_1_fam.ped").read_text().splitlines():
        fields = line.split("\t")
        pairs = [f.partition("/") for f in fields[5 : 5 + n_markers]]
        calls[fields[1]] = [(first, second) for first, _, second in pairs]
    return calls


def plink_positions(out: Path) -> list[int]:
    """Base-pair positions in `plink.map` order."""
    return [int(line.split()[3]) for line in (out / "plink" / "plink.map").open()]


def plink_calls(out: Path) -> dict[str, list[tuple[str, str]]]:
    """Allele-code pairs per individual from `plink.ped`."""
    calls = {}
    for line in (out / "plink" / "plink.ped").open():
        fields = line.split()
        codes = fields[6:]
        calls[fields[1]] = list(zip(codes[::2], codes[1::2], strict=True))
    return calls


def alt_count(
    pair: tuple[str, str], allele_a: str, allele_b: str, alt: str
) -> int | None:
    """Number of ALT alleles in a printed 1/2 pair, or `None` for a missing call."""
    if pair == ("0", "0"):
        return None
    bases = [{"1": allele_a, "2": allele_b}[code] for code in pair]
    return bases.count(alt)


def merlin_alt_frequency(freqs: tuple[float, float], alt_is_b: bool) -> float:
    """The ALT frequency MERLIN uses: its `.freq` value rescaled so the pair sums to 1."""
    p_a, p_b = freqs
    return (p_b if alt_is_b else p_a) / (p_a + p_b)


def expected_alt_frequency(alt_freq: float) -> float:
    """The sites-table ALT frequency after the 0.001 offset and MERLIN's rescaling."""
    return (alt_freq + 0.001) / 1.002


@settings(
    max_examples=200,
    deadline=None,
    suppress_health_check=[HealthCheck.too_slow],
)
@given(sites=drawn_sites())
def test_alt_allele_reaches_the_linkage_files(sites: list[Site]) -> None:
    with tempfile.TemporaryDirectory() as tmp:
        # Arrange
        directory = Path(tmp)
        called = [(SPACING * (i + 1), s) for i, s in enumerate(sites) if has_call(s)]

        # Act
        out = run_linkdatagen(directory, sites)

        # Assert
        annot = read_annotation_v2(directory / "annot.tsv.gz")[0].frame
        rows = {row["pos"]: row for row in annot.iter_rows(named=True)}
        names = merlin_markers(out)
        assert names == [rows[pos]["id"] for pos, _ in called]
        assert plink_positions(out) == [pos for pos, _ in called]
        freqs = merlin_frequencies(out)
        merlin = merlin_calls(out, len(names))
        plink = plink_calls(out)
        for j, (pos, site) in enumerate(called):
            a, b = rows[pos]["allele_a"], rows[pos]["allele_b"]
            alt_freq = merlin_alt_frequency(freqs[names[j]], site.alt == b)
            expected = expected_alt_frequency(site.alt_freq)
            assert abs(alt_freq - expected) <= FREQ_TOLERANCE, site
            for sample, gt in zip(SAMPLES, site.genotypes, strict=True):
                assert alt_count(merlin[sample][j], a, b, site.alt) == GENOTYPES[gt]
                assert alt_count(plink[sample][j], a, b, site.alt) == GENOTYPES[gt]
