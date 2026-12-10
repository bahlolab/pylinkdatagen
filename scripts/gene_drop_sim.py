"""Gene-drop simulation of family genotypes: pedigrees, inheritance, errors and VCF.

This module is the library behind `gene_drop.py`; it needs only numpy and polars.
It does not call `linkdatagen` or MERLIN. Founder haplotypes come from a phased
panel (already reduced to the annotation's sites). They are passed down a pedigree
with Poisson crossovers on a genetic map, so every simulated genotype is
Mendel-consistent before errors are added.

The inheritance is drawn locus-first. The simulation picks a locus, draws which
parental haplotype each meiosis transmits there, and only then draws crossovers
outward from the locus in both directions. This is exact for a no-interference
process and lets a planted trait be conditioned on cheaply (a rejection loop over a
handful of bits instead of whole chromosomes).

Planted traits follow the usual gene-drop design. One founder haplotype carries the
disease allele; affection follows from the copies a member carries and the
penetrances (`phenocopy` for none, `penetrance` for the genotypes that cause the
trait). A replicate is kept only when enough typed members are affected
(ascertainment). Phenocopy is the chance that a member without the trait-causing genotype
(no copy if dominant, fewer than two if recessive) is affected. Null replicates draw the inheritance with no trait and give the members a
fixed affection pattern.
"""

import hashlib
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import numpy as np
import polars as pl

Mode = Literal["dominant", "recessive"]
MAX_TRIES = 200_000
"""Locus draws before ascertainment is declared unreachable."""
DEPTH, QUALITY = 30, 99
"""FORMAT/DP and FORMAT/GQ written for every call; both pass the default filters."""


@dataclass(frozen=True)
class Member:
    """A pedigree member; untyped members have no calls in the VCF."""

    iid: str
    father: str | None
    mother: str | None
    sex: int
    typed: bool = True


@dataclass(frozen=True)
class Family:
    """A pedigree shape with the settings its scenarios need."""

    name: str
    members: tuple[Member, ...]
    mode: Mode
    planted_founder: str
    """The founder whose first haplotype carries the disease allele."""
    template_affected: frozenset[str]
    """Affected members in null replicates, where no locus decides affection."""
    min_affected_typed: int
    """Ascertainment: the least number of typed affected members in a kept replicate."""
    swap: tuple[str, str] | None = None
    """Two typed members whose VCF columns are exchanged in a sample-swap run."""
    sex_error: str | None = None
    """A typed member whose recorded sex is flipped in a sex-error run."""
    simulate: bool = True
    """Whether alternative replicates also run `merlin --simulate`. It is off for a
    family so large that one rerun takes minutes."""

    def by_id(self) -> dict[str, Member]:
        return {m.iid: m for m in self.members}

    def founders(self) -> list[str]:
        return [m.iid for m in self.members if m.father is None]

    def typed_ids(self) -> list[str]:
        return [m.iid for m in self.members if m.typed]


def _members(rows: list[tuple[str, str | None, str | None, int, bool]]) -> tuple:
    return tuple(Member(*row) for row in rows)


DOMINANT_3GEN = Family(
    name="dom3g",
    members=_members(
        [
            ("1", None, None, 1, False),
            ("2", None, None, 2, False),
            ("3", "1", "2", 1, True),
            ("4", None, None, 2, True),
            ("5", "1", "2", 2, True),
            ("6", None, None, 1, True),
            ("7", "1", "2", 1, True),
            ("8", "3", "4", 1, True),
            ("9", "3", "4", 2, True),
            ("10", "3", "4", 2, True),
            ("11", "6", "5", 1, True),
            ("12", "6", "5", 2, True),
            ("13", "6", "5", 2, True),
        ]
    ),
    mode="dominant",
    planted_founder="1",
    template_affected=frozenset({"1", "3", "5", "8", "10", "12"}),
    min_affected_typed=4,
    swap=("8", "11"),
    sex_error="9",
)
"""13 members over three generations; the grandparents are untyped (11 typed)."""

NUCLEAR_AFFECTED_SIBS = Family(
    name="nuc",
    members=_members(
        [
            ("1", None, None, 1, False),
            ("2", None, None, 2, False),
            ("3", "1", "2", 1, True),
            ("4", "1", "2", 2, True),
            ("5", "1", "2", 2, True),
            ("6", "1", "2", 1, True),
            ("7", "1", "2", 2, True),
        ]
    ),
    mode="dominant",
    planted_founder="1",
    template_affected=frozenset({"3", "4", "5"}),
    min_affected_typed=3,
)
"""Both parents missing; five typed siblings, three or more of them affected."""

FIRST_COUSINS = Family(
    name="cousin",
    members=_members(
        [
            ("1", None, None, 1, False),
            ("2", None, None, 2, False),
            ("3", "1", "2", 1, True),
            ("4", "1", "2", 2, True),
            ("5", None, None, 2, True),
            ("6", None, None, 1, True),
            ("7", "3", "5", 2, True),
            ("8", "6", "4", 1, True),
            ("9", "8", "7", 1, True),
            ("10", "8", "7", 2, True),
            ("11", "8", "7", 1, True),
        ]
    ),
    mode="recessive",
    planted_founder="1",
    template_affected=frozenset({"9", "10"}),
    min_affected_typed=2,
)
"""Children of first cousins (7 and 8); the shared grandparents are untyped."""

DOMINANT_4GEN = Family(
    name="dom4g",
    members=_members(
        [
            ("1", None, None, 1, False),
            ("2", None, None, 2, False),
            ("3", "1", "2", 1, False),
            ("4", "1", "2", 2, True),
            ("5", "1", "2", 1, True),
            ("6", None, None, 2, False),
            ("7", None, None, 1, True),
            ("13", None, None, 2, True),
            ("8", "3", "6", 1, True),
            ("9", "3", "6", 2, True),
            ("10", "3", "6", 1, True),
            ("11", "7", "4", 2, True),
            ("12", "7", "4", 1, True),
            ("14", "5", "13", 1, True),
            ("20", "5", "13", 2, True),
            ("15", None, None, 2, True),
            ("16", "8", "15", 2, True),
            ("17", "8", "15", 1, True),
            ("18", "8", "15", 2, True),
            ("19", "8", "15", 1, True),
        ]
    ),
    mode="dominant",
    planted_founder="1",
    template_affected=frozenset({"1", "3", "8", "10", "17", "19"}),
    min_affected_typed=5,
    swap=("9", "11"),
    sex_error="18",
    simulate=False,
)
"""20 members over four generations, 16 typed (the two great-grandparents, one of their
sons and his wife are untyped). Six founders (two grandparents and four married in)
all have children, so MERLIN's bit count 2n - f is 2 * 14 - 6 = 22, just under the
default limit of 24."""

FAMILIES = {
    f.name: f
    for f in (DOMINANT_3GEN, NUCLEAR_AFFECTED_SIBS, FIRST_COUSINS, DOMINANT_4GEN)
}


def merlin_bits(family: Family) -> int:
    """MERLIN's bit complexity 2n - f: n non-founders, f founders with a child."""
    parents = {p for m in family.members for p in (m.father, m.mother) if p}
    n = sum(1 for m in family.members if m.father is not None)
    f = sum(1 for m in family.members if m.father is None and m.iid in parents)
    return 2 * n - f


def seed_sequence(*key: str | int) -> np.random.SeedSequence:
    """A seed fixed by the key, e.g. scenario name, replicate and chromosome."""
    digest = hashlib.sha256("|".join(str(k) for k in key).encode()).digest()
    return np.random.SeedSequence(int.from_bytes(digest[:16], "little"))


def penetrances(mode: Mode, penetrance: float, phenocopy: float) -> tuple[float, ...]:
    """Penetrance for 0, 1 and 2 disease alleles."""
    if mode == "dominant":
        return (phenocopy, penetrance, penetrance)
    return (phenocopy, phenocopy, penetrance)


@dataclass(frozen=True)
class Trait:
    """The planted trait of an alternative replicate."""

    penetrance: float
    phenocopy: float


HapSet = list[np.ndarray]
"""A member's haplotypes as founder-label arrays: paternal then maternal."""


def n_haplotypes(member: Member, chrom: str) -> int:
    """Males have one X haplotype; everyone else two."""
    return 1 if chrom == "X" and member.sex == 1 else 2


def draw_bits(
    rng: np.random.Generator, family: Family, chrom: str
) -> dict[tuple[str, str], int]:
    """A random transmitted-haplotype bit for each meiosis with a choice."""
    bits: dict[tuple[str, str], int] = {}
    members = family.by_id()
    for m in family.members:
        if m.father is None or m.mother is None:
            continue
        if not (chrom == "X" and members[m.father].sex == 1):
            bits[(m.iid, "pat")] = int(rng.integers(2))
        bits[(m.iid, "mat")] = int(rng.integers(2))
    return bits


def locus_labels(
    family: Family, chrom: str, bits: dict[tuple[str, str], int]
) -> dict[str, list[int]]:
    """Founder haplotype labels carried at the locus by every member.

    Founder `k` (in pedigree order) has labels `2k` and `2k + 1`; a male X has `2k`.
    """
    founders = family.founders()
    out: dict[str, list[int]] = {}
    for m in family.members:
        if m.father is None or m.mother is None:
            k = founders.index(m.iid)
            out[m.iid] = [2 * k, 2 * k + 1][: n_haplotypes(m, chrom)]
            continue
        mother = out[m.mother]
        maternal = mother[bits[(m.iid, "mat")] % len(mother)]
        if n_haplotypes(m, chrom) == 1:
            out[m.iid] = [maternal]
            continue
        father = out[m.father]
        paternal = father[bits.get((m.iid, "pat"), 0) % len(father)]
        out[m.iid] = [paternal, maternal]
    return out


def disease_label(family: Family) -> int:
    """The founder haplotype label that carries the disease allele."""
    return 2 * family.founders().index(family.planted_founder)


def draw_affection(
    rng: np.random.Generator,
    family: Family,
    labels: dict[str, list[int]],
    trait: Trait,
) -> dict[str, int]:
    """Affection (1 or 2) from disease copies and the penetrances."""
    pen = penetrances(family.mode, trait.penetrance, trait.phenocopy)
    disease = disease_label(family)
    status = {}
    for m in family.members:
        copies = sum(1 for label in labels[m.iid] if label == disease)
        status[m.iid] = 2 if rng.random() < pen[copies] else 1
    return status


def draw_planted_locus(
    rng: np.random.Generator, family: Family, trait: Trait
) -> tuple[dict[tuple[str, str], int], dict[str, int]]:
    """Locus inheritance and affection, redrawn until enough typed members are affected."""
    typed = set(family.typed_ids())
    for _ in range(MAX_TRIES):
        bits = draw_bits(rng, family, "1")
        status = draw_affection(rng, family, locus_labels(family, "1", bits), trait)
        if sum(1 for i, s in status.items() if i in typed and s == 2) >= (
            family.min_affected_typed
        ):
            return bits, status
    raise ValueError(f"{family.name}: ascertainment not reached in {MAX_TRIES} draws")


def meiosis(
    rng: np.random.Generator,
    parent: HapSet,
    cm: np.ndarray,
    locus: int,
    bit: int,
) -> tuple[np.ndarray, int]:
    """A transmitted haplotype and its number of crossovers.

    The haplotype at `locus` is the parent's `bit`-th. Crossovers are a Poisson
    process of one per Morgan (`cm` is in centimorgans) drawn outward from the
    locus, and each flips the parental haplotype copied. A single haplotype (male X)
    is copied whole.
    """
    if len(parent) == 1:
        return parent[0].copy(), 0
    right = rng.uniform(cm[locus], cm[-1], rng.poisson((cm[-1] - cm[locus]) / 100))
    left = rng.uniform(cm[0], cm[locus], rng.poisson((cm[locus] - cm[0]) / 100))
    right.sort()
    left.sort()
    flips = np.empty(cm.size, dtype=np.int64)
    flips[locus:] = np.searchsorted(right, cm[locus:], side="right")
    flips[:locus] = left.size - np.searchsorted(left, cm[:locus], side="right")
    which = (bit + flips) % 2
    return np.where(which == 0, parent[0], parent[1]), int(right.size + left.size)


@dataclass(frozen=True)
class Maps:
    """Genetic positions in cM of one chromosome's sites."""

    male: np.ndarray
    female: np.ndarray
    average: np.ndarray


def drop_chromosome(
    rng: np.random.Generator,
    family: Family,
    chrom: str,
    maps: Maps,
    locus: int,
    bits: dict[tuple[str, str], int],
) -> tuple[dict[str, HapSet], int]:
    """Founder labels at every site for every member; also the crossovers drawn."""
    founders = family.founders()
    n = maps.average.size
    haps: dict[str, HapSet] = {}
    crossovers = 0
    for m in family.members:
        if m.father is None or m.mother is None:
            k = founders.index(m.iid)
            labels = [2 * k, 2 * k + 1][: n_haplotypes(m, chrom)]
            haps[m.iid] = [np.full(n, label, dtype=np.int16) for label in labels]
            continue
        maternal, a = meiosis(
            rng, haps[m.mother], maps.female, locus, bits[(m.iid, "mat")]
        )
        crossovers += a
        if n_haplotypes(m, chrom) == 1:
            haps[m.iid] = [maternal]
            continue
        father_cm = maps.female if chrom == "X" else maps.male
        paternal, b = meiosis(
            rng, haps[m.father], father_cm, locus, bits.get((m.iid, "pat"), 0)
        )
        crossovers += b
        haps[m.iid] = [paternal, maternal]
    return haps, crossovers


def founder_rows(
    rng: np.random.Generator, family: Family, chrom: str, n_panel: int
) -> np.ndarray:
    """Panel haplotype (row) for each founder label, without repeats.

    Labels are 2k and 2k + 1 for founder k. A male X uses only 2k, and the unused
    labels get row 0, which nothing reads.
    """
    founders = family.founders()
    used = [
        2 * k + j
        for k, f in enumerate(founders)
        for j in range(n_haplotypes(family.by_id()[f], chrom))
    ]
    if n_panel < len(used):
        raise ValueError(f"the panel has {n_panel} haplotypes, {len(used)} are needed")
    rows = np.zeros(2 * len(founders), dtype=np.int64)
    rows[used] = rng.choice(n_panel, size=len(used), replace=False)
    return rows


def alt_alleles(
    haps: dict[str, HapSet], rows: np.ndarray, panel: np.ndarray, iid: str
) -> list[np.ndarray]:
    """Alternate-allele indicators (0 or 1) of one member's haplotypes."""
    sites = np.arange(panel.shape[1])
    return [panel[rows[h], sites] for h in haps[iid]]


def genotype_codes(alleles: list[np.ndarray]) -> np.ndarray:
    """Alternate-allele count of a member: 0 to 2, or 0 and 1 for a single haplotype."""
    return np.sum(alleles, axis=0).astype(np.int8)


def add_missing_calls(
    rng: np.random.Generator, codes: np.ndarray, missing_rate: float
) -> np.ndarray:
    """Set each call missing (-1) with probability `missing_rate`."""
    out = codes.copy()
    out[rng.random(out.size) < missing_rate] = -1
    return out


def add_genotype_errors(
    rng: np.random.Generator, codes: np.ndarray, haploid: bool, error_rate: float
) -> np.ndarray:
    """Replace each call with another genotype with probability `error_rate`.

    An error replaces a call with another genotype. A diploid homozygote becomes a
    heterozygote nine times in ten and the other homozygote otherwise; a
    heterozygote becomes either homozygote with equal chance. A haploid call flips.
    """
    out = codes.astype(np.int8).copy()
    wrong = rng.random(out.size) < error_rate
    if haploid:
        out[wrong] = 1 - out[wrong]
    else:
        pick = rng.random(out.size)
        het = out == 1
        to_het = ~het & (pick < 0.9)
        out_other = np.where(out == 0, 2, 0).astype(np.int8)
        new = np.where(het, np.where(pick < 0.5, 0, 2), np.where(to_het, 1, out_other))
        out = np.where(wrong, new, out).astype(np.int8)
    return out


def pedigree_text(
    family: Family, status: dict[str, int], sex_error: bool = False
) -> str:
    """A six-column PED; `sex_error` flips the recorded sex of `family.sex_error`."""
    lines = []
    for m in family.members:
        sex = m.sex
        if sex_error and m.iid == family.sex_error:
            sex = 3 - sex
        lines.append(
            f"{family.name.upper()} {m.iid} {m.father or 0} {m.mother or 0} "
            f"{sex} {status[m.iid]}\n"
        )
    return "".join(lines)


def vcf_header(samples: list[str], chroms: list[str], lengths: dict[str, int]) -> str:
    """A VCF 4.2 header with GRCh38 contig lengths and GT, DP and GQ."""
    lines = [
        "##fileformat=VCFv4.2",
        *(f"##contig=<ID=chr{c},length={lengths[c]}>" for c in chroms),
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">',
        "\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
            + samples
        ),
    ]
    return "\n".join(lines) + "\n"


def call_strings(codes: np.ndarray, haploid: bool) -> np.ndarray:
    """VCF sample fields for one member's codes (-1 is missing)."""
    suffix = f":{DEPTH}:{QUALITY}"
    if haploid:
        table = np.array([".", f"0{suffix}", f"1{suffix}"])
    else:
        table = np.array(["./.", f"0/0{suffix}", f"0/1{suffix}", f"1/1{suffix}"])
    return table[codes.astype(np.int64) + 1]


def vcf_records(
    chrom: str,
    pos: np.ndarray,
    ref: np.ndarray,
    alt: np.ndarray,
    calls: list[np.ndarray],
) -> pl.DataFrame:
    """One chromosome's VCF rows; `calls` holds each sample's field strings."""
    n = pos.size
    columns: dict[str, pl.Series | np.ndarray] = {
        "chrom": np.full(n, f"chr{chrom}"),
        "pos": pos,
        "id": np.full(n, "."),
        "ref": ref,
        "alt": alt,
        "qual": np.full(n, "50"),
        "filter": np.full(n, "PASS"),
        "info": np.full(n, "."),
        "format": np.full(n, "GT:DP:GQ"),
    }
    columns.update({f"s{i}": c for i, c in enumerate(calls)})
    return pl.DataFrame(columns)


def append_records(path: Path, records: pl.DataFrame) -> None:
    """Append VCF rows (no header, no quoting) to `path`."""
    with path.open("ab") as handle:
        records.write_csv(
            handle, separator="\t", include_header=False, quote_style="never"
        )


def swapped(samples: list[str], pair: tuple[str, str]) -> list[str]:
    """Which sample's calls go in each column once `pair` is exchanged."""
    a, b = pair
    return [b if s == a else a if s == b else s for s in samples]
