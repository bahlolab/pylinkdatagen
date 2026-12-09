#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2", "polars>=1", "pylinkdatagen"]
#
# [tool.uv.sources]
# pylinkdatagen = { path = "..", editable = true }
# ///
"""Simulate a small three-generation family for the tutorial and the tests.

    uv run scripts/simulate_family.py OUTDIR

writes `family.vcf` (12 typed members), `annot.tsv.gz` (a synthetic version-2
annotation on a 1 cM per Mb map) and one pedigree per planted trait,
`dominant.ped` and `x_recessive.ped`, then prints where each trait was planted.

The family of 14 is simulated over chromosomes 1, 2 and X with a fixed seed. A fully
penetrant dominant trait is planted on chromosome 1 and an X-linked recessive trait
on X by fixing which parental haplotype each meiosis passes on at the trait locus;
affected status then follows from the simulated inheritance. Genotype errors are
planted in one child on chromosome 2 for MERLIN's error check. The data are
synthetic: positions use GRCh38 coordinates but the alleles are made up.
tests/test_merlin_scripts.py and tests/test_tutorial.py use this module.
"""

import argparse
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation

SEED = 76
FAMILY = "FAM"
STEM = "fam"
SITES = 600
SPACING = 100_000
"""Sites every 100 kb; with the 1 cM per Mb map, every 0.1 cM."""
SITE_CM = SPACING / 1_000_000
"""The distance between neighbouring sites in cM."""
X_START = 3_000_000
"""First X site, beyond GRCh38 PAR1 (which ends at 2,781,479)."""
CHROMOSOMES = {"1": 1_000_000, "2": 1_000_000, "X": X_START}
"""First site of each chromosome."""


@dataclass(frozen=True)
class Member:
    """A pedigree member; `typed` members have calls in the VCF."""

    iid: str
    father: str | None
    mother: str | None
    sex: int
    typed: bool = True


MEMBERS = (
    Member("1", None, None, 1, typed=False),
    Member("2", None, None, 2, typed=False),
    Member("3", "1", "2", 1),
    Member("4", None, None, 2),
    Member("5", "1", "2", 2),
    Member("6", None, None, 1),
    Member("7", "1", "2", 1),
    Member("8", "3", "4", 1),
    Member("9", "3", "4", 2),
    Member("10", "3", "4", 1),
    Member("11", "6", "5", 1),
    Member("12", "6", "5", 2),
    Member("13", "6", "5", 1),
    Member("14", "6", "5", 1),
)


@dataclass(frozen=True)
class Trait:
    """A planted trait: its locus, carriers of the disease haplotype and model."""

    name: str
    chrom: str
    locus_cm: float
    founder: str
    """The founder whose first haplotype carries the disease allele."""
    carriers: frozenset[str]
    model: str
    """The README's example model name to analyse with."""

    def affected(self, member: Member, copies: int) -> bool:
        """Fully penetrant: dominant on one copy, X-linked recessive in males."""
        if self.chrom == "X":
            return copies == 2 or (member.sex == 1 and copies == 1)
        return copies >= 1


DOMINANT = Trait(
    name="dominant",
    chrom="1",
    locus_cm=31.0,
    founder="1",
    carriers=frozenset({"1", "3", "5", "8", "10", "12", "13"}),
    model="Rare_dominant",
)
X_RECESSIVE = Trait(
    name="x_recessive",
    chrom="X",
    locus_cm=33.0,
    founder="2",
    carriers=frozenset({"2", "3", "5", "9", "11", "13", "14"}),
    model="Rare_recessive",
)
TRAITS = (DOMINANT, X_RECESSIVE)


def site_cm(chrom: str) -> np.ndarray:
    """Genetic positions of a chromosome's sites under the 1 cM per Mb map."""
    return (CHROMOSOMES[chrom] + SPACING * np.arange(SITES)) / 1_000_000


def haplotype_count(member: Member, chrom: str) -> int:
    return 1 if chrom == "X" and member.sex == 1 else 2


def meiosis(
    rng: np.random.Generator, haplotypes: list[np.ndarray], cm: np.ndarray, start: int
) -> np.ndarray:
    """One transmitted haplotype: `start` at the first site, Haldane crossovers."""
    if len(haplotypes) == 1:
        return haplotypes[0].copy()
    crossovers = rng.uniform(cm[0], cm[-1], rng.poisson((cm[-1] - cm[0]) / 100))
    switched = (np.searchsorted(np.sort(crossovers), cm) % 2).astype(bool)
    which = np.where(switched, 1 - start, start)
    return np.where(which == 0, haplotypes[0], haplotypes[1])


def disease_label(trait: Trait) -> int:
    """Founder haplotypes are labelled 2 * founder index + 0 or 1."""
    founders = [m.iid for m in MEMBERS if m.father is None]
    return 2 * founders.index(trait.founder)


def planted_meiosis(
    rng: np.random.Generator,
    parent: list[np.ndarray],
    cm: np.ndarray,
    trait: Trait | None,
    carrier: bool,
) -> np.ndarray:
    """A meiosis that passes the disease haplotype at the locus to carriers only.

    The haplotype at the locus is fixed, then crossovers are drawn; a meiosis
    whose locus does not end up as planted is drawn again. A parent whose every
    haplotype carries the disease allele cannot have a non-carrier child.
    """
    if trait is None:
        return meiosis(rng, parent, cm, int(rng.integers(2)))
    locus = int(np.searchsorted(cm, trait.locus_cm))
    at_locus = [h[locus] == disease_label(trait) for h in parent]
    if all(at_locus) and not carrier:
        raise ValueError(f"{trait.name}: a non-carrier child of a homozygous carrier")
    while True:
        child = meiosis(rng, parent, cm, int(rng.integers(2)))
        if not any(at_locus) or (child[locus] == disease_label(trait)) == carrier:
            return child


def simulate_inheritance(
    rng: np.random.Generator,
) -> dict[str, dict[str, list[np.ndarray]]]:
    """Founder haplotype labels per site, by chromosome and member.

    Each member's haplotypes are paternal then maternal; males have one X.
    """
    founders = [m.iid for m in MEMBERS if m.father is None]
    planted = {trait.chrom: trait for trait in TRAITS}
    inheritance: dict[str, dict[str, list[np.ndarray]]] = {}
    for chrom in CHROMOSOMES:
        cm = site_cm(chrom)
        trait = planted.get(chrom)
        haps: dict[str, list[np.ndarray]] = {}
        for member in MEMBERS:
            carrier = trait is not None and member.iid in trait.carriers
            if member.father is None or member.mother is None:
                k = founders.index(member.iid)
                labels = [2 * k, 2 * k + 1][: haplotype_count(member, chrom)]
                haps[member.iid] = [np.full(SITES, label) for label in labels]
                continue
            maternal = planted_meiosis(rng, haps[member.mother], cm, trait, carrier)
            if chrom == "X" and member.sex == 1:
                haps[member.iid] = [maternal]
                continue
            paternal = planted_meiosis(rng, haps[member.father], cm, trait, carrier)
            haps[member.iid] = [paternal, maternal]
        inheritance[chrom] = haps
    return inheritance


def disease_copies(
    inheritance: dict[str, dict[str, list[np.ndarray]]], trait: Trait
) -> dict[str, np.ndarray]:
    """Copies of the disease haplotype each member carries, per site."""
    label = disease_label(trait)
    return {
        iid: sum((h == label).astype(int) for h in haps)
        for iid, haps in inheritance[trait.chrom].items()
    }


def planted_segment(
    inheritance: dict[str, dict[str, list[np.ndarray]]], trait: Trait
) -> tuple[float, float]:
    """The cM interval around the locus where every member carries as at the locus.

    Inside it the trait segregates exactly with the disease haplotype, so the
    parametric LOD peaks there.
    """
    cm = site_cm(trait.chrom)
    locus = int(np.searchsorted(cm, trait.locus_cm))
    copies = disease_copies(inheritance, trait)
    same = np.all([c == c[locus] for c in copies.values()], axis=0)
    left = locus
    while left > 0 and same[left - 1]:
        left -= 1
    right = locus
    while right < SITES - 1 and same[right + 1]:
        right += 1
    return float(cm[left]), float(cm[right])


def affection(
    inheritance: dict[str, dict[str, list[np.ndarray]]], trait: Trait
) -> dict[str, int]:
    """Affection status (1 unaffected, 2 affected) from copies at the locus."""
    locus = int(np.searchsorted(site_cm(trait.chrom), trait.locus_cm))
    copies = disease_copies(inheritance, trait)
    return {
        m.iid: 2 if trait.affected(m, int(copies[m.iid][locus])) else 1 for m in MEMBERS
    }


def allele_frequencies(rng: np.random.Generator) -> dict[str, np.ndarray]:
    return {chrom: rng.uniform(0.2, 0.8, SITES) for chrom in CHROMOSOMES}


def founder_alleles(
    rng: np.random.Generator, freqs: dict[str, np.ndarray]
) -> dict[str, np.ndarray]:
    """Alternate-allele indicators per founder haplotype label and site."""
    labels = 2 * sum(1 for m in MEMBERS if m.father is None)
    return {
        chrom: (rng.random((labels, SITES)) < freq).astype(int)
        for chrom, freq in freqs.items()
    }


def site_table(freqs: dict[str, np.ndarray]) -> pl.DataFrame:
    return pl.concat(
        pl.DataFrame(
            {
                "chrom": f"chr{chrom}",
                "pos": first + SPACING * np.arange(SITES),
                "id": ".",
                "ref": "A",
                "alt": "G",
                "ALL": freqs[chrom],
            }
        )
        for chrom, first in CHROMOSOMES.items()
    )


def genetic_map() -> pl.DataFrame:
    """1 cM per Mb on every chromosome."""
    return pl.DataFrame(
        {
            "chrom": [c for c in CHROMOSOMES for _ in range(2)],
            "pos": [0, 200_000_000] * len(CHROMOSOMES),
            "cm": [0.0, 200.0] * len(CHROMOSOMES),
        }
    )


Calls = dict[str, dict[str, list[np.ndarray]]]
"""Alleles (0 REF, 1 ALT) per chromosome, typed member and haplotype."""


def member_calls(
    inheritance: dict[str, dict[str, list[np.ndarray]]],
    alleles: dict[str, np.ndarray],
) -> Calls:
    """Each typed member's alleles, from founder alleles and inheritance."""
    return {
        chrom: {
            m.iid: [
                alleles[chrom][h, np.arange(SITES)] for h in inheritance[chrom][m.iid]
            ]
            for m in MEMBERS
            if m.typed
        }
        for chrom in CHROMOSOMES
    }


ERROR_CHILD = next(m for m in MEMBERS if m.iid == "8")
ERROR_CHROM = "2"


def plant_errors(calls: Calls) -> list[str]:
    """Mendel-consistent genotype errors in one child, which MERLIN's --error flags.

    About every 5 cM on chromosome 2, the first site where both parents are
    heterozygous and the child is homozygous gets the other homozygote: a double
    recombinant over 0.2 cM. Returns the marker names linkdatagen gives them.
    """
    family = calls[ERROR_CHROM]
    assert ERROR_CHILD.father is not None and ERROR_CHILD.mother is not None
    het = (family[ERROR_CHILD.father][0] != family[ERROR_CHILD.father][1]) & (
        family[ERROR_CHILD.mother][0] != family[ERROR_CHILD.mother][1]
    )
    child = family[ERROR_CHILD.iid]
    candidate = het & (child[0] == child[1])
    cm = site_cm(ERROR_CHROM)
    names = []
    for target in np.arange(5.0, cm[-1] - 1.0, 5.0):
        sites = np.flatnonzero(candidate & (cm >= target))
        if sites.size == 0:
            raise ValueError(f"no site to plant an error at or past {target} cM")
        i = int(sites[0])
        for haplotype in child:
            haplotype[i] = 1 - haplotype[i]
        candidate[: i + 1] = False
        names.append(f"{ERROR_CHROM}:{CHROMOSOMES[ERROR_CHROM] + SPACING * i}:A:G")
    return names


def vcf_records(calls: Calls) -> list[str]:
    """VCF lines for the typed members; males are haploid on X."""
    lines = []
    for chrom, first in CHROMOSOMES.items():
        for i in range(SITES):
            gts = ["/".join(str(a[i]) for a in haps) for haps in calls[chrom].values()]
            lines.append(
                f"chr{chrom}\t{first + SPACING * i}\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t"
                + "\t".join(f"{gt}:30:99" for gt in gts)
            )
    return lines


def pedigree_text(status: dict[str, int]) -> str:
    return "".join(
        f"{FAMILY} {m.iid} {m.father or 0} {m.mother or 0} {m.sex} {status[m.iid]}\n"
        for m in MEMBERS
    )


@dataclass(frozen=True)
class Simulation:
    vcf: Path
    annot: Path
    status: dict[str, dict[str, int]]
    segments: dict[str, tuple[float, float]]
    errors: list[str]
    """Markers with a planted genotype error in ERROR_CHILD."""


def simulate(directory: Path) -> Simulation:
    """Write the VCF and annotation; return affection, segments and errors."""
    rng = np.random.default_rng(SEED)
    inheritance = simulate_inheritance(rng)
    freqs = allele_frequencies(rng)
    calls = member_calls(inheritance, founder_alleles(rng, freqs))
    errors = plant_errors(calls)
    annot = directory / "annot.tsv.gz"
    write_annotation(
        annot,
        build_annotation(site_table(freqs), genetic_map()),
        BuildInfo("GRCh38", "simulated", "simulated", "simulated", "test"),
    )
    typed = [m.iid for m in MEMBERS if m.typed]
    contigs = [(f"chr{c}", 200_000_000) for c in CHROMOSOMES]
    vcf = directory / "family.vcf"
    vcf.write_text(
        vcf_header(typed, contigs=contigs) + "\n".join(vcf_records(calls)) + "\n"
    )
    return Simulation(
        vcf=vcf,
        annot=annot,
        status={t.name: affection(inheritance, t) for t in TRAITS},
        segments={t.name: planted_segment(inheritance, t) for t in TRAITS},
        errors=errors,
    )


def vcf_header(
    samples: Sequence[str],
    contigs: Sequence[tuple[str, int]] = (("chr1", 1000), ("chrX", 1000)),
    extra: Sequence[str] = (),
) -> str:
    """A VCF 4.2 header declaring GT, DP and GQ, ending with the column line."""
    lines = [
        "##fileformat=VCFv4.2",
        *(f"##contig=<ID={name},length={length}>" for name, length in contigs),
        *extra,
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">',
        "\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
            + list(samples)
        ),
    ]
    return "\n".join(lines) + "\n"


def write_simulation(directory: Path) -> Simulation:
    """Write the VCF, annotation and one pedigree per trait into `directory`."""
    directory.mkdir(parents=True, exist_ok=True)
    sim = simulate(directory)
    for trait in TRAITS:
        (directory / f"{trait.name}.ped").write_text(
            pedigree_text(sim.status[trait.name])
        )
    return sim


def main(argv: Sequence[str] | None = None) -> None:
    summary = (__doc__ or "").strip().split("\n")[0]
    parser = argparse.ArgumentParser(description=summary)
    parser.add_argument("outdir", type=Path, help="folder to write the files into")
    args = parser.parse_args(argv)
    sim = write_simulation(args.outdir)
    for trait in TRAITS:
        left, right = sim.segments[trait.name]
        print(
            f"{trait.name}: planted on chromosome {trait.chrom} at "
            f"{trait.locus_cm} cM; the LOD is highest from {left:.1f} to {right:.1f} cM"
        )


if __name__ == "__main__":
    main()
