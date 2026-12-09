"""Property test: a site's ALT allele survives from the VCF to MERLIN and PLINK files.

Each example builds a sites table with drawn REF and ALT bases (in either
alphabetical order), ALT frequencies and chromosomes (1, or X outside the
pseudoautosomal regions), runs it through the annotation builder, writes a VCF of
drawn genotypes for a family with two males and runs `linkdatagen run`. The printed
genotypes, read back through the allele A that the run lists in `orderedSNPs.txt`,
must carry as many ALT alleles as the VCF calls, and the MERLIN frequency of the ALT
allele must match the sites table. The PLINK map must give each marker its
chromosome slot, its rs name (or ID) and its position.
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
from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation

PEDIGREE = "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 1 2\nF C2 P1 P2 2 2\n"
SAMPLES = ("P1", "P2", "C1", "C2")
MALES = frozenset({"P1", "C1"})
CHROMOSOMES = {"1": 1, "X": 23}
"""Annotation chromosome and its linkage slot."""
CONTIGS = (("chr1", 248_956_422), ("chrX", 156_040_895))
START = 3_000_000
"""First position, past the GRCh38 X PAR1 (which ends at 2,781,479)."""
SPACING = 10_000
FREQ_TOLERANCE = 0.0015
"""Two `%.3f` roundings in `.freq` plus the six-decimal annotation rounding."""

GENOTYPES = {
    **{gt: 0 for gt in ("0/0", "0|0", "0")},
    **{gt: 1 for gt in ("0/1", "1/0", "0|1", "1|0")},
    **{gt: 2 for gt in ("1/1", "1|1", "1")},
    **{gt: None for gt in ("./.", ".|.", ".")},
    **{gt: None for gt in ("./0", "0/.", "./1", "1/.", ".|1", "0|.")},
}
"""VCF genotype text and its number of ALT alleles; `None` is a missing call.

A haploid call counts as homozygous (divergence 27). A half-missing call is
missing, because both alleles must be REF or the site's ALT to count. A male
heterozygous X call is also printed as missing (see `expected_count`).
"""

PAIRS = [(ref, alt) for ref in "ACGT" for alt in "ACGT" if ref != alt]

frequencies = st.one_of(
    st.sampled_from([0.0, 1e-6, 0.0004, 0.5, 0.9996, 1 - 1e-6, 1.0]),
    st.floats(min_value=0.0, max_value=1.0, allow_nan=False),
)


@dataclass(frozen=True)
class Site:
    """One drawn site: chromosome, position, alleles, rs name, ALT frequency, calls."""

    chrom: str
    pos: int
    ref: str
    alt: str
    rsid: str | None
    alt_freq: float
    genotypes: tuple[str, ...]

    @property
    def slot(self) -> int:
        """The linkage chromosome slot: 1 to 22, or 23 for X."""
        return CHROMOSOMES[self.chrom]

    @property
    def marker_id(self) -> str:
        """The annotation ID, which MERLIN files print as the marker name."""
        return f"{self.chrom}:{self.pos}:{self.ref}:{self.alt}"

    @property
    def plink_name(self) -> str:
        """The name in `plink.map`: the rs name when there is one, else the ID."""
        return self.rsid or self.marker_id


@dataclass(frozen=True)
class LinkageFiles:
    """What `linkdatagen run` wrote, parsed: MERLIN and PLINK files and allele A."""

    merlin_names: dict[int, list[str]]
    merlin_freqs: dict[str, tuple[float, float]]
    merlin_calls: dict[int, dict[str, list[tuple[str, str]]]]
    plink_map: list[tuple[int, str, int]]
    plink_calls: dict[str, list[tuple[str, str]]]
    allele_a: dict[str, str]


@st.composite
def drawn_sites(draw: st.DrawFn) -> list[Site]:
    """Sites on chromosome 1 or X with REF and ALT an ordered pair of distinct bases.

    At least one call is made, since `linkdatagen run` stops when no site has one.
    """
    n = draw(st.integers(min_value=1, max_value=8))
    sites = [
        Site(
            draw(st.sampled_from(sorted(CHROMOSOMES))),
            START + SPACING * (i + 1),
            *draw(st.sampled_from(PAIRS)),
            draw(st.sampled_from([None, f"rs{i + 1}"])),
            draw(frequencies),
            draw(st.tuples(*[st.sampled_from(sorted(GENOTYPES))] * len(SAMPLES))),
        )
        for i in range(n)
    ]
    assume(any(has_call(s) for s in sites))
    assume(sex_check_defined(sites))
    return sorted(sites, key=lambda s: (s.slot, s.pos))


def has_call(site: Site) -> bool:
    """Whether any sample has a called genotype at the site."""
    return any(GENOTYPES[gt] is not None for gt in site.genotypes)


def sex_check_defined(sites: list[Site]) -> bool:
    """Whether the sex check can be computed, which `run` needs even when off (#97).

    It cannot when, in either sex, every sample with an X call is heterozygous at
    all of its X calls.
    """
    for group in (MALES, set(SAMPLES) - MALES):
        all_het = []
        for i, sample in enumerate(SAMPLES):
            if sample not in group:
                continue
            calls = [GENOTYPES[s.genotypes[i]] for s in sites if s.chrom == "X"]
            called = [c for c in calls if c is not None]
            if called:
                all_het.append(all(c == 1 for c in called))
        if all_het and all(all_het):
            return False
    return True


def site_table(sites: list[Site]) -> pl.DataFrame:
    """A sites table with one population, `ALL`."""
    return pl.DataFrame(
        {
            "chrom": [f"chr{s.chrom}" for s in sites],
            "pos": [s.pos for s in sites],
            "id": [s.rsid or "." for s in sites],
            "ref": [s.ref for s in sites],
            "alt": [s.alt for s in sites],
            "ALL": [s.alt_freq for s in sites],
        }
    )


def genetic_map() -> pl.DataFrame:
    """A linear map of 1 cM per 10 kb on chromosomes 1 and X."""
    return pl.DataFrame(
        {
            "chrom": [c for c in CHROMOSOMES for _ in range(2)],
            "pos": [0, 4_000_000] * len(CHROMOSOMES),
            "cm": [0.0, 400.0] * len(CHROMOSOMES),
        }
    )


def write_vcf(path: Path, sites: list[Site]) -> None:
    """A VCF of the drawn genotypes, every call passing the depth and quality filters."""
    header = vcf_header(SAMPLES, contigs=CONTIGS)
    records = [
        f"chr{s.chrom}\t{s.pos}\t.\t{s.ref}\t{s.alt}\t50\tPASS\t.\tGT:DP:GQ\t"
        + "\t".join(f"{gt}:30:99" for gt in s.genotypes)
        for s in sites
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
        "--sex-check", "off",
        "--relatedness-check", "off",
    ]  # fmt: skip
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    return out


def merlin_file(out: Path, slot: int, ext: str) -> Path:
    """A per-chromosome MERLIN file."""
    return out / "merlin" / f"merlin_{slot}_fam.{ext}"


def merlin_markers(out: Path, slot: int) -> list[str]:
    """Marker names in `.map` order for one slot; none if the slot has no file."""
    path = merlin_file(out, slot, "map")
    if not path.exists():
        return []
    return [line.split("\t")[1] for line in path.read_text().splitlines()[1:]]


def merlin_frequencies(out: Path, slot: int) -> dict[str, tuple[float, float]]:
    """Allele 1 and allele 2 frequencies by marker name from one slot's `.freq`."""
    path = merlin_file(out, slot, "freq")
    if not path.exists():
        return {}
    lines = path.read_text().splitlines()
    freqs = {}
    for m_line, f_line in zip(lines[::2], lines[1::2], strict=True):
        _, p, q = f_line.split()
        freqs[m_line.split()[1]] = (float(p), float(q))
    return freqs


def merlin_calls(
    out: Path, slot: int, n_markers: int
) -> dict[str, list[tuple[str, str]]]:
    """Allele-code pairs per individual from one slot's `.ped` file."""
    path = merlin_file(out, slot, "ped")
    if not path.exists():
        return {}
    calls = {}
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        pairs = [f.partition("/") for f in fields[5 : 5 + n_markers]]
        calls[fields[1]] = [(first, second) for first, _, second in pairs]
    return calls


def plink_map(out: Path) -> list[tuple[int, str, int]]:
    """Slot, marker name and base-pair position in `plink.map` order."""
    rows = (line.split() for line in (out / "plink" / "plink.map").open())
    return [(int(slot), name, int(pos)) for slot, name, _, pos in rows]


def plink_calls(out: Path) -> dict[str, list[tuple[str, str]]]:
    """Allele-code pairs per individual from `plink.ped`."""
    calls = {}
    for line in (out / "plink" / "plink.ped").open():
        fields = line.split()
        codes = fields[6:]
        calls[fields[1]] = list(zip(codes[::2], codes[1::2], strict=True))
    return calls


def ordered_allele_a(out: Path) -> dict[str, str]:
    """Allele A (code 1) by marker name from `orderedSNPs.txt`."""
    lines = (out / "orderedSNPs.txt").read_text().splitlines()[1:]
    rows = (line.split("\t") for line in lines)
    return {fields[1]: fields[3] for fields in rows if len(fields) > 3}


def read_outputs(out: Path) -> LinkageFiles:
    """Parse the MERLIN, PLINK and ordered-marker files of a run."""
    slots = CHROMOSOMES.values()
    names = {slot: merlin_markers(out, slot) for slot in slots}
    return LinkageFiles(
        merlin_names=names,
        merlin_freqs={
            k: v for s in slots for k, v in merlin_frequencies(out, s).items()
        },
        merlin_calls={s: merlin_calls(out, s, len(names[s])) for s in slots},
        plink_map=plink_map(out),
        plink_calls=plink_calls(out),
        allele_a=ordered_allele_a(out),
    )


def alt_count(pair: tuple[str, str], allele_a: str, site: Site) -> int | None:
    """Number of ALT alleles in a printed 1/2 pair, or `None` for a missing call.

    Allele 2 is whichever of the site's REF and ALT is not allele A.
    """
    if pair == ("0", "0"):
        return None
    allele_b = site.alt if allele_a == site.ref else site.ref
    bases = [{"1": allele_a, "2": allele_b}[code] for code in pair]
    return bases.count(site.alt)


def printed_counts(
    files: LinkageFiles, called: list[Site]
) -> dict[tuple[str, int, str], int | None]:
    """ALT count of each printed call, keyed by (program, position, sample)."""
    counts = {}
    for j, site in enumerate(called):
        a = files.allele_a[site.marker_id]
        k = files.merlin_names[site.slot].index(site.marker_id)
        for sample in SAMPLES:
            merlin = files.merlin_calls[site.slot][sample][k]
            counts["merlin", site.pos, sample] = alt_count(merlin, a, site)
            plink = files.plink_calls[sample][j]
            counts["plink", site.pos, sample] = alt_count(plink, a, site)
    return counts


def printed_alt_frequencies(
    files: LinkageFiles, called: list[Site]
) -> dict[int, float]:
    """The ALT frequency MERLIN uses at each position: `.freq` rescaled to sum to 1."""
    freqs = {}
    for site in called:
        p_a, p_b = files.merlin_freqs[site.marker_id]
        alt_is_b = site.alt != files.allele_a[site.marker_id]
        freqs[site.pos] = (p_b if alt_is_b else p_a) / (p_a + p_b)
    return freqs


def expected_count(site: Site, sample: str, gt: str) -> int | None:
    """The ALT count a call prints as: its VCF count, with male X hets missing."""
    count = GENOTYPES[gt]
    if site.chrom == "X" and sample in MALES and count == 1:
        return None
    return count


def expected_counts(called: list[Site]) -> dict[tuple[str, int, str], int | None]:
    """Expected ALT count of each printed call, keyed as in `printed_counts`."""
    return {
        (program, site.pos, sample): expected_count(site, sample, gt)
        for program in ("merlin", "plink")
        for site in called
        for sample, gt in zip(SAMPLES, site.genotypes, strict=True)
    }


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
        called = [s for s in sites if has_call(s)]
        names = {
            slot: [s.marker_id for s in called if s.slot == slot]
            for slot in CHROMOSOMES.values()
        }
        plink_rows = [(s.slot, s.plink_name, s.pos) for s in called]
        counts = expected_counts(called)
        freqs = {s.pos: expected_alt_frequency(s.alt_freq) for s in called}

        # Act
        files = read_outputs(run_linkdatagen(Path(tmp), sites))
        printed = printed_counts(files, called)
        printed_freqs = printed_alt_frequencies(files, called)

        # Assert
        assert files.plink_map == plink_rows
        assert files.merlin_names == names
        assert all(files.allele_a[s.marker_id] in (s.ref, s.alt) for s in called)
        assert printed == counts
        for pos, freq in printed_freqs.items():
            assert abs(freq - freqs[pos]) <= FREQ_TOLERANCE, pos
