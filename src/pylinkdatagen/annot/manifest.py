"""Build a version-2 array annotation from an Illumina Infinium manifest.

Illumina publishes each chip's manifest as a CSV with an `[Assay]` section (one row
per probe) and a `[Controls]` section. A GenomeStudio FinalReport names a probe by the
manifest's `Name` column, which is why `Name` becomes the annotation's `id`.

The Top-strand alleles that a FinalReport reports come from `IlmnStrand` and `SNP`: a
`TOP` probe's `SNP` alleles are the Top alleles, and a `BOT` probe's are their
complement. `TopGenomicSeq` carries the Top alleles in its `[A/G]` bracket, which
checks them. The reference build and the position are those the manifest holds in
`GenomeBuild` and `MapInfo`. Frequencies are those of 1000 Genomes sites tables at the
same chromosome and position, matched by allele (the site's alleles are forward-strand,
so they equal the Top alleles or their complement), and genetic positions come from a
genetic map for the same build.

Nothing here writes files or prints.
"""

import hashlib
import re
import zlib
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from pylinkdatagen import tool_version
from pylinkdatagen.annot.pipeline import panel_conflicts
from pylinkdatagen.chromosomes import AUTOSOMES_AND_X, bare_chroms, canonical_build
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation_v2 import COLUMNS, SEX_MAP_COLUMNS
from pylinkdatagen.io.compressed import open_text, read_tsv
from pylinkdatagen.match import complement
from pylinkdatagen.options import MIN_SPAN_AF
from pylinkdatagen.resources.build import (
    BuildInfo,
    add_genetic_positions,
    chromosome_order,
    drop_multiallelic,
    metadata,
    population_columns,
    read_eagle_map,
    read_sites,
)


class ManifestError(InputError):
    """A problem with the manifests or the build; `param_hint` names the command line
    parameter that the message is about."""

    def __init__(self, message: str, param_hint: str = "--manifest") -> None:
        super().__init__(message)
        self.param_hint = param_hint


REQUIRED_COLUMNS = (
    "IlmnID",
    "Name",
    "IlmnStrand",
    "SNP",
    "GenomeBuild",
    "Chr",
    "MapInfo",
    "TopGenomicSeq",
)
BUILD_NUMBERS = {"GRCh37": "37", "GRCh38": "38"}
"""The `GenomeBuild` value of a manifest, by canonical build."""
NAME_KINDS = (
    "rs",
    "prefixed_rs",
    "rs_probe",
    "rs_other",
    "exm",
    "kgp",
    "kg_position",
    "position",
    "other",
)
"""Classes of marker name: `rs123`, `GSA-rs123`, `rs123.1`, `ilmnseq_rs123`, `exm123`, `kgp123`,
`1kg_6_30053363`, a chromosome and position such as `1:103380393`, and everything else."""
BRACKET = re.compile(r"\[([ACGT])/([ACGT])\]")
BASES = ("A", "C", "G", "T")


@dataclass(frozen=True)
class ManifestCounts:
    """What a manifest holds and what building an annotation left out, by reason.

    The counts of names, indels and ambiguous SNPs are over every probe of the
    manifest. The drop counts follow the order of the steps, so each marker is counted
    once, at the first step that left it out.
    """

    probes: int
    names: dict[str, int]
    """Probes by kind of name, one of `NAME_KINDS`."""
    with_rs: int
    """Probes whose name holds an rs ID (`rs`, `prefixed_rs`, `rs_probe` and `rs_other`)."""
    indels: int
    ambiguous: int
    """Strand-ambiguous A/T and C/G SNPs."""
    duplicate_names: int
    """Probes whose `Name` another probe has too."""
    duplicate_positions: int
    """Kept markers (autosomes and X, two different bases) that share a chromosome and
    position with another kept marker."""
    dropped: dict[str, int]
    """Probes left out of the annotation, by reason."""
    top_mismatch: int
    """SNPs whose Top alleles from `IlmnStrand` and `SNP` differ from the bracket of
    `TopGenomicSeq`. They are left out (counted in `dropped`)."""


@dataclass(frozen=True)
class ManifestConfig:
    """Inputs and header descriptions of one `annot from-manifest`."""

    manifests: tuple[Path, ...]
    sites: tuple[Path, ...]
    genetic_map: Path
    build: str
    panel: str
    map_name: str
    frequencies: str
    male_map: Path | None = None
    female_map: Path | None = None
    panel_vcfs: tuple[Path, ...] = ()
    """Full panel files; a site that conflicts with them gets no frequency."""
    min_span_af: float = MIN_SPAN_AF
    phase3_deletions: bool = False
    """Read panel deletions as 1000 Genomes phase 3 writes them."""


@dataclass(frozen=True)
class UnionCounts:
    """What combining the manifests and joining the sites left out or kept."""

    in_manifests: dict[int, int]
    """Markers by the number of manifests that kept them, over the union. A manifest
    that holds a name but left its probe out (an unsupported strand, say) does not count."""
    conflicting_names: int
    """Names whose position or alleles differ between manifests, left out."""
    repeated_names: int
    """Names left out because a manifest holds them more than once (a FinalReport could
    not tell the probes apart), not counted in `conflicting_names`."""
    reduced_markers: int
    """Markers left out because another marker has the same chromosome, position and
    alleles and was preferred (see `reduce_shared_positions`)."""
    dropped: dict[str, int]
    """Markers left out when frequencies were joined, by reason."""


@dataclass(frozen=True)
class ManifestResult:
    """The built annotation, its header lines and the counts."""

    annotation: pl.DataFrame
    meta: dict[str, str]
    counts: dict[str, ManifestCounts]
    """Counts of each manifest, by file name."""
    union: UnionCounts


def file_sha256(path: Path) -> str:
    """The SHA-256 of a file, as hex."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def assay_rows(path: Path) -> tuple[int, int]:
    """The line of the `[Assay]` column header and the number of probe rows after it.

    The rows end at the `[Controls]` heading, or at the end of the file.
    """
    start = None
    count = 0
    with open_text(path) as handle:
        for number, line in enumerate(handle):
            if start is None:
                if line.startswith("IlmnID,"):
                    start = number
                continue
            if line.startswith("["):
                break
            # Blank lines and lines of commas are counted: the reader returns them as
            # rows of nulls, which `read_manifest` drops.
            count += 1
    if start is None:
        raise ManifestError(f"{path}: no [Assay] section with an IlmnID column line")
    return start, count


def read_manifest(path: Path) -> pl.DataFrame:
    """The probes of a manifest CSV as text columns, without the controls."""
    try:
        start, count = assay_rows(path)
        frame = read_tsv(path, separator=",", skip_rows=start, n_rows=count)
    except (
        pl.exceptions.PolarsError,
        UnicodeDecodeError,
        OSError,
        EOFError,
        zlib.error,
    ) as error:
        raise ManifestError(f"{path}: cannot read as a manifest: {error}") from error
    missing = [c for c in REQUIRED_COLUMNS if c not in frame.columns]
    if missing:
        raise ManifestError(f"{path}: missing columns {', '.join(missing)}")
    return frame.filter(pl.col("Name").is_not_null())


def name_kind() -> pl.Expr:
    """The kind of each marker name, one of `NAME_KINDS`."""
    name = pl.col("Name")
    return (
        pl.when(name.str.contains(r"^rs\d+$"))
        .then(pl.lit("rs"))
        .when(name.str.contains(r"^(?:[A-Za-z0-9]+[-:])+rs\d+(?:-[ACGT]{2})?$"))
        .then(pl.lit("prefixed_rs"))
        .when(name.str.contains(r"^rs\d+\.\d+$"))
        .then(pl.lit("rs_probe"))
        .when(name.str.contains(r"rs\d+"))
        .then(pl.lit("rs_other"))
        .when(name.str.starts_with("exm"))
        .then(pl.lit("exm"))
        .when(name.str.starts_with("kgp"))
        .then(pl.lit("kgp"))
        .when(name.str.starts_with("1kg_"))
        .then(pl.lit("kg_position"))
        .when(name.str.contains(r"^(?:chr)?[0-9XYM]+[:-]\d+"))
        .then(pl.lit("position"))
        .otherwise(pl.lit("other"))
    )


def rs_id() -> pl.Expr:
    """The `rsid` of a marker: its manifest `Name` when that is `rs123` or holds an rs
    ID behind a prefix (`GSA-rs123`), and null otherwise.

    The `rsid` is the whole name, not the rs ID inside it. A chip can hold both `rs123`
    and `GSA-rs123`, and `plink.map` prints `rsid`, so the inner ID would repeat and
    would name the marker differently from the MERLIN files.
    """
    name = pl.col("Name")
    return (
        pl.when(
            name.str.contains(r"^rs\d+$")
            | name.str.contains(r"^(?:[A-Za-z0-9]+[-:])+rs\d+(?:-[ACGT]{2})?$")
        )
        .then(name)
        .otherwise(None)
    )


def top_alleles(frame: pl.DataFrame) -> pl.DataFrame:
    """Add `first` and `second`, the Top-strand alleles in alphabetical order, from
    `IlmnStrand` and `SNP`, and `bracket_first`, `bracket_second` from `TopGenomicSeq`.

    A probe with no pair of bases in `SNP` (an insertion or deletion), or with a strand
    other than `TOP` and `BOT`, has null alleles.
    """
    snp = pl.col("SNP").str.extract_groups(r"^\[([ACGT])/([ACGT])\]$")
    bracket = pl.col("TopGenomicSeq").str.extract_groups(BRACKET.pattern)
    one, two = snp.struct.field("1"), snp.struct.field("2")
    top = pl.col("IlmnStrand")
    same = top == "TOP"
    flipped = top == "BOT"
    first = pl.when(same).then(one).when(flipped).then(complement(one))
    second = pl.when(same).then(two).when(flipped).then(complement(two))
    return frame.with_columns(
        pl.min_horizontal(first, second).alias("first"),
        pl.max_horizontal(first, second).alias("second"),
        pl.min_horizontal(bracket.struct.field("1"), bracket.struct.field("2")).alias(
            "bracket_first"
        ),
        pl.max_horizontal(bracket.struct.field("1"), bracket.struct.field("2")).alias(
            "bracket_second"
        ),
    )


def ambiguous() -> pl.Expr:
    """SNPs whose Top alleles are each other's complement (A/T and C/G)."""
    return pl.col("second") == complement(pl.col("first"))


def count_manifest(frame: pl.DataFrame) -> dict[str, int]:
    """Counts over every probe that do not depend on the build or the sites."""
    kinds = frame.select(name_kind().alias("kind"))["kind"].value_counts()
    names = {k: 0 for k in NAME_KINDS} | dict(
        zip(kinds["kind"], kinds["count"], strict=True)
    )
    is_indel = pl.col("SNP").str.contains(r"^\[[ID]/[ID]\]$")
    # From the `SNP` bases, since a PLUS or MINUS probe has no Top alleles here.
    pair = pl.col("SNP").str.extract_groups(r"^\[([ACGT])/([ACGT])\]$")
    is_ambiguous = complement(pair.struct.field("1")) == pair.struct.field("2")
    return {
        **{f"name_{k}": v for k, v in names.items()},
        "indels": frame.select(is_indel.sum()).item(),
        "ambiguous": frame.select(is_ambiguous.sum()).item(),
        "duplicate_names": frame.select(pl.col("Name").is_duplicated().sum()).item(),
    }


def select_markers(
    frame: pl.DataFrame, build: str
) -> tuple[pl.DataFrame, dict[str, int], int]:
    """Markers that can be in a version-2 array annotation, with counts of the probes
    left out by reason, and the SNPs whose Top alleles disagree with `TopGenomicSeq`.

    Each probe is counted once, for the first step that drops it. The result has
    `id`, `rsid`, `chrom`, `pos`, `allele_a` and `allele_b`.
    """
    wanted = BUILD_NUMBERS[build]
    dropped: dict[str, int] = {}

    def keep(current: pl.DataFrame, reason: str, rule: pl.Expr) -> pl.DataFrame:
        kept = current.filter(rule)
        dropped[reason] = current.height - kept.height
        return kept

    # Some rows of the v2.0 manifest say `37.2`, a patch of the same build.
    # Repeated names are found over every probe, as `union_markers` does.
    unique = keep(frame, "duplicate_name", ~pl.col("Name").is_duplicated())
    # The build is decided from the placed probes (`Chr` is not 0) that have one. A
    # probe with a null or empty `GenomeBuild` is left out and counted.
    build_text = pl.col("GenomeBuild").fill_null("").str.strip_chars()
    placed_probes = unique.filter(bare_chroms(pl.col("Chr")) != "0")
    with_build = placed_probes.filter(build_text != "")
    # `GenomeBuild` is `37`, `38` or a patch such as `37.2`; GRCh38 and hg38 are read too.
    number = (
        build_text.str.to_lowercase()
        .str.replace(r"^(?:grch|hg|b)", "")
        .str.replace(r"^19", "37")
        .str.split(".")
        .list.first()
    )
    other_build = with_build.filter(number != wanted)
    if other_build.height:
        raise ManifestError(
            f"the manifest is on build {other_build['GenomeBuild'][0]}, not {build}"
        )
    if with_build.is_empty() and placed_probes.height:
        raise ManifestError(f"the manifest has no GenomeBuild, so not {build}")
    built = keep(
        unique,
        "no_genome_build",
        (bare_chroms(pl.col("Chr")) == "0") | (build_text != ""),
    )
    # A SNV on a PLUS or MINUS strand (some v4 probes) has no Top alleles here.
    stranded = keep(
        built,
        "unsupported_strand",
        pl.col("IlmnStrand").is_in(("TOP", "BOT"))
        | ~pl.col("SNP").str.contains(r"^\[[ACGT]/[ACGT]\]$"),
    )
    typed = keep(
        top_alleles(stranded),
        "no_snv_alleles",
        pl.col("first").is_not_null() & (pl.col("first") != pl.col("second")),
    )
    placed = keep(
        typed.with_columns(
            bare_chroms(pl.col("Chr")).alias("chrom"),
            pl.col("MapInfo").cast(pl.Int64, strict=False).alias("pos"),
        ),
        "off_autosomes_and_x_or_unplaced",
        pl.col("chrom").is_in(AUTOSOMES_AND_X) & (pl.col("pos") > 0),
    )
    # r997 and the run both drop strand-ambiguous SNPs; their Top strand says nothing
    # about the forward strand, so a frequency could not be given the right allele.
    unambiguous = keep(placed, "ambiguous", ~ambiguous())
    mismatch = unambiguous.filter(
        pl.col("bracket_first").is_not_null()
        & (
            (pl.col("bracket_first") != pl.col("first"))
            | (pl.col("bracket_second") != pl.col("second"))
        )
    ).height
    agreeing = keep(
        unambiguous,
        "top_alleles_disagree_with_sequence",
        pl.col("bracket_first").is_null()
        | (
            (pl.col("bracket_first") == pl.col("first"))
            & (pl.col("bracket_second") == pl.col("second"))
        ),
    )
    # The FinalReport reader and the run need allele A to be the first Top allele.
    a_first = keep(agreeing, "top_allele_not_a_first", pl.col("first") == "A")
    markers = a_first.select(
        pl.col("Name").alias("id"),
        rs_id().alias("rsid"),
        "chrom",
        "pos",
        pl.col("first").alias("allele_a"),
        pl.col("second").alias("allele_b"),
    )
    return markers, dropped, mismatch


def forward_frequencies(markers: pl.DataFrame, sites: pl.DataFrame) -> pl.DataFrame:
    """Join the sites' frequencies to the markers by chromosome and position and
    return them as frequencies of Top allele B.

    A site's `ref` and `alt` are forward-strand bases. They equal the marker's Top
    alleles, or their complement when the Top strand is the reverse strand. A marker
    whose site has other alleles gets no frequency. The result has the boolean columns
    `has_site`, `matched` and `multiallelic_site` (several site records at the position,
    so none is used) besides the markers and their frequencies.
    """
    pops = population_columns(sites)
    bare = sites.with_columns(bare_chroms(pl.col("chrom")))
    single = drop_multiallelic(bare)
    several = (
        bare.group_by("chrom", "pos")
        .len()
        .filter(pl.col("len") > 1)
        .select("chrom", "pos", pl.lit(True).alias("multiallelic_site"))
    )
    joined = markers.join(
        several, on=["chrom", "pos"], how="left", maintain_order="left"
    ).with_columns(pl.col("multiallelic_site").fill_null(False))
    joined = joined.join(
        single.select("chrom", "pos", "ref", "alt", *pops),
        on=["chrom", "pos"],
        how="left",
        maintain_order="left",
    )
    a, b = pl.col("allele_a"), pl.col("allele_b")
    ref, alt = pl.col("ref"), pl.col("alt")
    forward = ((ref == a) & (alt == b)) | ((ref == b) & (alt == a))
    reverse = ((ref == complement(a)) & (alt == complement(b))) | (
        (ref == complement(b)) & (alt == complement(a))
    )
    allele_b_is_alt = (forward & (alt == b)) | (reverse & (alt == complement(b)))
    matched = forward | reverse
    oriented = joined.with_columns(
        *(
            pl.when(matched)
            .then(pl.when(allele_b_is_alt).then(pl.col(p)).otherwise(1 - pl.col(p)))
            .alias(p)
            for p in pops
        ),
        matched.alias("matched"),
        pl.col("ref").is_not_null().alias("has_site"),
    )
    return oriented.drop("ref", "alt")


def duplicate_positions(markers: pl.DataFrame) -> int:
    """Markers that share a chromosome and position with another marker."""
    return markers.select((pl.len().over("chrom", "pos") > 1).sum()).item()


def probe_places(probes: pl.DataFrame) -> pl.DataFrame:
    """The place of every probe, before any filtering: `id`, `chrom` and `pos` as the
    manifest gives them, the Top alleles (null for a probe that has none), and
    `repeated`, whether the manifest holds the name more than once, and `snv`, whether
    the probe is a SNV (`[A/G]` and the like) rather than an insertion or deletion."""
    return top_alleles(probes).select(
        pl.col("Name").alias("id"),
        bare_chroms(pl.col("Chr")).alias("chrom"),
        pl.col("MapInfo").cast(pl.Int64, strict=False).alias("pos"),
        pl.col("first").alias("allele_a"),
        pl.col("second").alias("allele_b"),
        pl.col("Name").is_duplicated().alias("repeated"),
        pl.col("SNP")
        .str.contains(r"^\[[ACGT]/[ACGT]\]$")
        .fill_null(False)
        .alias("snv"),
    )


def union_markers(
    per_manifest: Sequence[pl.DataFrame], places: Sequence[pl.DataFrame]
) -> tuple[pl.DataFrame, dict[int, int], int, int]:
    """The markers of several manifests as one table, one row per marker name.

    `places` holds `probe_places` of every manifest. A name that every manifest
    holding it agrees on (the same chromosome, position and Top alleles, whether or
    not that manifest kept it) is one marker. Top alleles are compared only where
    both probes have them, since a PLUS or MINUS strand probe has none. A name that is
    an insertion or deletion in one manifest and a SNV in another is left out too. A name whose
    place or alleles differ between manifests is left out, even when only one manifest
    kept it, since another placed it elsewhere (on Y, XY or 0, say). So is a name
    that any manifest repeats. The markers have the extra column `manifests`, the
    number of manifests that hold the name in any probe, kept or not, which is how many
    FinalReports can report it. Returns the markers, the number of markers by how many
    manifests kept them, the number of kept names left out for a different place or
    alleles, and the number left out because a manifest repeats them.
    """
    conflicting = (
        pl.concat(places, how="vertical")
        .group_by("id")
        .agg(
            pl.col("repeated").any().alias("repeated"),
            pl.col("snv").n_unique().alias("kinds"),
            pl.struct("chrom", "pos").n_unique().alias("places"),
            pl.struct("allele_a", "allele_b")
            .filter(pl.col("allele_a").is_not_null())
            .n_unique()
            .alias("alleles"),
        )
        .filter(
            pl.col("repeated")
            | (pl.col("places") > 1)
            | (pl.col("alleles") > 1)
            | (pl.col("kinds") > 1)
        )
        .select("id", "repeated")
    )
    stacked = pl.concat(per_manifest, how="vertical")
    summary = stacked.group_by("id").agg(pl.len().alias("n"))
    holders = (
        pl.concat([p.select("id").unique() for p in places], how="vertical")
        .group_by("id")
        .agg(pl.len().alias("manifests"))
    )
    consistent = summary.join(conflicting, on="id", how="anti")
    markers = (
        stacked.join(consistent.select("id"), on="id", how="semi")
        .unique(subset="id", keep="first", maintain_order=True)
        .join(
            holders,
            on="id",
            how="left",
            maintain_order="left",
        )
    )
    by_count = consistent["n"].value_counts()
    in_manifests = dict(sorted(zip(by_count["n"], by_count["count"], strict=True)))
    flagged = summary.join(conflicting, on="id", how="inner")
    repeated = conflicting.filter(pl.col("repeated")).height
    other = flagged.filter(~pl.col("repeated")).height
    return markers, in_manifests, other, repeated


def reduce_shared_positions(markers: pl.DataFrame) -> tuple[pl.DataFrame, int]:
    """One marker for each chromosome, position and pair of Top alleles.

    A chip can hold a SNP under two names, such as `rs123` and `GSA-rs123`, or as a
    second `_ilmndup` probe, and the run would treat the copies as independent markers
    at one position. The kept name is, in order, the name that the most manifests hold,
    then a plain `rs123` name, and the first by name. Markers at one position with
    different alleles are all kept. `markers` needs the column `manifests`. Returns
    the markers in their order and the number left out.
    """
    plain = pl.col("id").str.contains(r"^rs\d+$")
    kept = (
        markers.with_row_index("order")
        .sort(
            ["manifests", plain, "id"],
            descending=[True, True, False],
            maintain_order=True,
        )
        .unique(
            subset=["chrom", "pos", "allele_a", "allele_b"],
            keep="first",
            maintain_order=True,
        )
        .sort("order")
        .drop("order")
    )
    return kept, markers.height - kept.height


def manifest_counts(
    probes: pl.DataFrame,
    markers: pl.DataFrame,
    dropped: dict[str, int],
    mismatch: int,
) -> ManifestCounts:
    """The counts of one manifest, from its probes and the markers `select_markers`
    kept."""
    overall = count_manifest(probes)
    return ManifestCounts(
        probes=probes.height,
        names={k: overall[f"name_{k}"] for k in NAME_KINDS},
        with_rs=sum(
            overall[f"name_{k}"] for k in ("rs", "prefixed_rs", "rs_probe", "rs_other")
        ),
        indels=overall["indels"],
        ambiguous=overall["ambiguous"],
        duplicate_names=overall["duplicate_names"],
        duplicate_positions=duplicate_positions(markers),
        dropped=dropped,
        top_mismatch=mismatch,
    )


def at_stage[**P, T](
    param_hint: str, step: Callable[P, T], *args: P.args, **kwargs: P.kwargs
) -> T:
    """Call `step`. A problem with the input it reads (an `InputError` that names no
    parameter, or an unreadable or malformed file) becomes a `ManifestError` with
    `param_hint`."""
    try:
        return step(*args, **kwargs)
    except ManifestError:
        raise
    except (
        InputError,
        pl.exceptions.PolarsError,
        OSError,
        ValueError,
        EOFError,
        zlib.error,
    ) as error:
        raise ManifestError(str(error), param_hint) from error


def build_from_manifest(config: ManifestConfig) -> ManifestResult:
    """Read manifests, sites tables and maps and build the array annotation.

    With several manifests, such as the versions of one chip, the annotation holds
    the union of their markers, so one file serves FinalReports of any of them.
    Only chromosomes that the sites tables cover are kept, so a build from one
    chromosome's sites gives an annotation of that chromosome. Markers with no
    frequency in any population are left out, since the run needs one.
    """
    build = canonical_build(config.build)
    if build not in BUILD_NUMBERS:
        raise ManifestError(
            f"unknown build {config.build!r}; use GRCh37 or GRCh38", "--build"
        )
    names = [path.name for path in config.manifests]
    commas = [n for n in names if "," in n]
    if commas:
        raise ManifestError(
            f"the manifest file name {commas[0]!r} contains a comma, which the header "
            "uses to separate manifest names; rename the file"
        )
    if len(set(names)) != len(names):
        raise ManifestError("the manifests must have different file names")
    counts: dict[str, ManifestCounts] = {}
    selected = []
    places = []
    for path in config.manifests:
        probes = read_manifest(path)
        try:
            markers, dropped, mismatch = select_markers(probes, build)
        except ManifestError as error:
            raise ManifestError(f"{path}: {error}") from error
        counts[path.name] = manifest_counts(probes, markers, dropped, mismatch)
        selected.append(markers)
        places.append(probe_places(probes))
    united, in_manifests, conflicting, repeated = union_markers(selected, places)
    combined, reduced = reduce_shared_positions(united)
    if combined.is_empty():
        raise ManifestError(
            "no manifest probe is a usable marker (a SNV with Top alleles, on "
            "chromosomes 1 to 22 or X, not strand-ambiguous, and not a name that "
            "differs between manifests)"
        )
    sites = at_stage("SITES", read_sites, config.sites)
    pops = population_columns(sites)
    if not pops:
        raise ManifestError(
            "the sites tables have no frequency columns after chrom, pos, id, ref "
            "and alt",
            "SITES",
        )
    chroms = set(sites.select(bare_chroms(pl.col("chrom")).unique())["chrom"])
    inside = combined.filter(pl.col("chrom").is_in(chroms))
    left_out = {"chromosome_not_in_sites": combined.height - inside.height}
    panel_filter = None
    if config.panel_vcfs:
        exclusions = at_stage(
            "--panel-vcf",
            panel_conflicts,
            sites,
            config.panel_vcfs,
            config.min_span_af,
            config.phase3_deletions,
        )
        # A site that conflicts with the full panel may sit on an indel or inside a
        # common deletion that the biallelic sites table lacks, so its marker gets
        # no frequency.
        excluded = inside.join(
            exclusions.select("chrom", "pos").unique(), on=["chrom", "pos"], how="semi"
        )
        left_out["panel_conflict"] = excluded.height
        inside = inside.join(
            excluded.select("chrom", "pos"), on=["chrom", "pos"], how="anti"
        )
        panel_filter = f"conflicts_removed; min_span_af={config.min_span_af:g}"
        if config.phase3_deletions:
            panel_filter += "; phase3_deletions"
    joined = forward_frequencies(inside, sites)
    several = joined.filter(pl.col("multiallelic_site"))
    left_out["multiallelic_site"] = several.height
    sited = joined.filter(pl.col("has_site"))
    left_out["no_site_at_position"] = joined.height - sited.height - several.height
    agreeing = sited.filter(pl.col("matched"))
    left_out["site_alleles_differ"] = sited.height - agreeing.height
    has_frequency = agreeing.filter(pl.any_horizontal(pl.col(*pops).is_not_null()))
    left_out["site_without_frequency"] = agreeing.height - has_frequency.height
    if has_frequency.is_empty():
        raise ManifestError(
            "no manifest marker has a frequency in the sites tables", "SITES"
        )
    sex_maps = {
        column: (option, at_stage(option, read_eagle_map, path))
        for column, option, path in (
            ("cm_male", "--male-map", config.male_map),
            ("cm_female", "--female-map", config.female_map),
        )
        if path is not None
    }
    mapped = at_stage(
        "--map",
        add_genetic_positions,
        has_frequency.drop("has_site", "matched", "multiallelic_site"),
        at_stage("--map", read_eagle_map, config.genetic_map),
    )
    for column, (option, sex_map) in sex_maps.items():
        mapped = at_stage(
            option, add_genetic_positions, mapped, sex_map, column, required=False
        )
    sex_columns = [c for c in SEX_MAP_COLUMNS if c in sex_maps]
    annotation = chromosome_order(
        mapped.with_columns(
            pl.lit(None, pl.String).alias("ref"), pl.lit(None, pl.String).alias("alt")
        ).select(*COLUMNS, *sex_columns, *pops)
    )
    info = BuildInfo(
        build=build,
        panel=f"Illumina manifest {', '.join(names)} with {config.panel}",
        genetic_map=config.map_name,
        frequencies=config.frequencies,
        tool=tool_version(),
        panel_filter=panel_filter,
    )
    meta = {
        **metadata(info, pops),
        "manifest": ",".join(names),
        "manifest_sha256": ",".join(file_sha256(p) for p in config.manifests),
    }
    union = UnionCounts(in_manifests, conflicting, repeated, reduced, left_out)
    return ManifestResult(annotation, meta, counts, union)
