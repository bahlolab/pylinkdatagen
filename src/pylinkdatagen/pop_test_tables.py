"""Tables of the population tests: `popHetTest.txt`, `popHetTestDetails.txt` and
`bestPopTest.txt`, laid out as r997 writes them."""

from collections.abc import Collection
from pathlib import Path

from pylinkdatagen.io.output import write_text
from pylinkdatagen.options import PopHetMode
from pylinkdatagen.pop_tests import (
    AUTOSOME,
    GENOME,
    R997_MISSING,
    X_CODE,
    BestPopTest,
    Block,
    PopHetTest,
    Tally,
)

POP_HET_TABLE = "popHetTest.txt"
POP_HET_DETAILS = "popHetTestDetails.txt"
BEST_POP_TABLE = "bestPopTest.txt"

RULE = "-------"
"""One column of a dashed line."""

SPACER = "\n\t\t\t\t\t"
"""The start of a line that continues the table's header or an `Expect` row."""

DETAIL_MODES = frozenset(
    {PopHetMode.VERBOSE, PopHetMode.PER_CHR, PopHetMode.PER_CHR_VERBOSE}
)
"""The modes that also write `popHetTestDetails.txt`."""


def chi_text(
    chi: float | None, width: int, places: int, *, chromosome: bool = False
) -> str:
    """A chi-square, or where it cannot be computed `NA`, or -9 for a chromosome."""
    if chi is None:
        if chromosome:
            chi = R997_MISSING
        else:
            return f"{'NA':>{width}}"
    return f"{chi:{width}.{places}f}"


def pop_het_summary(test: PopHetTest) -> str:
    """The text of `popHetTest.txt`: each individual's genome and autosome chi-square."""
    lines = ["Family\tMember\tSex\tGenomeChi^2\tAutosomeChi^2"]
    autosome = test.autosome_chi2()
    for k, person in enumerate(test.individuals):
        genome = test.genome.tallies[k].chi2
        lines.append(
            f"{person.fid}\t{person.iid}\t{person.sex}\t"
            f"{chi_text(genome, 7, 3)}\t{chi_text(autosome[k], 8, 3)}"
        )
    return "\n".join(lines) + "\n"


def rule_row(test: PopHetTest) -> str:
    """A dashed line across the table: six columns, then six for each individual."""
    row = "\t".join([RULE] * 6)
    return row + "".join("\t" + "\t".join([RULE] * 6) for _ in test.individuals)


def column_headings(test: PopHetTest, mode: PopHetMode) -> str:
    """The second line of the headings, and each individual's column names."""
    first = f"Chromosome\t#SNPs\t{test.population}_Heterozygosity\tExHomAA\tExHetAB\tExHomBB"
    if mode in (PopHetMode.VERBOSE, PopHetMode.PER_CHR_VERBOSE):
        each = "\tMissing\tGeno\tHom_AA\tHet_AB\tHom_BB\t chi^2"
    else:
        each = "\tObsGeno\tObsMiss\tObHomAA\tObHetAB\tObHomBB\t chi^2"
    return "\n" + first + each * len(test.individuals)


def observed_cells(tally: Tally, mode: PopHetMode, *, chromosome: bool) -> str:
    """One individual's observed counts in a row of the details table."""
    if mode in (PopHetMode.VERBOSE, PopHetMode.PER_CHR_VERBOSE):
        return (
            f"\t{tally.miss:7d}\tObserve\t{tally.hom_aa:7d}\t{tally.het:7d}"
            f"\t{tally.hom_bb:7d}\t"
        )
    return (
        f"\t{tally.geno:7d}\t{tally.miss:7d}\t{tally.hom_aa:7d}\t{tally.het:7d}"
        f"\t{tally.hom_bb:7d}\t{chi_text(tally.chi2, 7, 2, chromosome=chromosome)}"
    )


def expected_cells(tally: Tally, *, chromosome: bool) -> str:
    """One individual's expected counts and chi-square, on an `Expect` row."""
    het = f"{'0':>7}" if tally.hemizygous else f"{tally.exp_het:7.1f}"
    return (
        f"\t\tExpect\t{tally.exp_aa:7.1f}\t{het}\t{tally.exp_bb:7.1f}"
        f"\t{chi_text(tally.chi2, 7, 2, chromosome=chromosome)}"
    )


def block_row(block: Block, mode: PopHetMode, *, name: str | None = None) -> str:
    """A chromosome, autosome or genome row, with its Expect row where verbose."""
    label = name or block.label
    lead = (
        f"{label}\t{block.snps:7d}\t{block.mean_het:7.4f}\t{block.exp_aa:7.1f}"
        f"\t{block.exp_het:7.1f}\t{block.exp_bb:7.1f}"
    )
    chromosome = block.label not in (AUTOSOME, GENOME)
    row = lead + "".join(
        observed_cells(t, mode, chromosome=chromosome) for t in block.tallies
    )
    if mode in (PopHetMode.VERBOSE, PopHetMode.PER_CHR_VERBOSE):
        row += SPACER + "".join(
            expected_cells(t, chromosome=chromosome) for t in block.tallies
        )
    return row


def chromosome_label(block: Block) -> str:
    """A chromosome's number as r997 prints it, X as 23, in four columns."""
    number = X_CODE if block.label == "X" else int(block.label)
    return f"{number:4d}"


def per_chromosome_text(
    test: PopHetTest, mode: PopHetMode, shown: Collection[str] | None
) -> str:
    """The rows of each chromosome, for the modes that give them."""
    if mode not in (PopHetMode.PER_CHR, PopHetMode.PER_CHR_VERBOSE):
        return ""
    rows = [
        "\n" + block_row(b, mode, name=chromosome_label(b))
        for b in test.chromosomes
        if shown is None or b.label in shown
    ]
    return "\n" + rule_row(test) + "".join(rows)


def pop_het_details(
    test: PopHetTest, mode: PopHetMode, shown: Collection[str] | None
) -> str:
    """The text of `popHetTestDetails.txt` for a mode other than `summary`.

    `shown` names the chromosomes to list, or is None for all of them.
    """
    families = "".join(
        f"\t|----\t\tFamily:\t{p.fid}\t\t  ----|" for p in test.individuals
    )
    members = "".join(
        f"\t|----\tMember:\t{p.iid}\tsex:\t{p.sex}\t  ----|" for p in test.individuals
    )
    text = SPACER + families + SPACER + members + column_headings(test, mode)
    text += per_chromosome_text(test, mode, shown)
    if test.autosome is not None:
        text += "\n" + rule_row(test)
        text += "\n" + block_row(test.autosome, mode, name="autosome")
    # r997 ends the line only after an autosome row (divergence 53).
    text += "\n" + rule_row(test) + "\n" + block_row(test.genome, mode, name="genome")
    text += "\n" + rule_row(test)
    text += (
        "\nFor samples with missing genotypes, the expected counts are adjusted "
        "accordingly with respect to the allele frequencies for the specific missing "
        "SNP data."
    )
    if mode is PopHetMode.PER_CHR:
        text += (
            '\nUsing "--pop-het-test verbose" or "--pop-het-test per-chr-verbose" '
            "will show sample specific expected counts."
        )
    return text + "\n"


def write_pop_het_tables(
    out: Path, test: PopHetTest, mode: PopHetMode, shown: Collection[str] | None
) -> None:
    """`popHetTest.txt`, and `popHetTestDetails.txt` for the modes that have it."""
    write_text(out / POP_HET_TABLE, pop_het_summary(test))
    if mode in DETAIL_MODES:
        write_text(out / POP_HET_DETAILS, pop_het_details(test, mode, shown))


def best_pop_text(best: BestPopTest) -> str:
    """The text of `bestPopTest.txt`: autosomal chi-square by population."""
    columns = 2 + len(best.populations)
    rule = "\t".join([RULE] * columns) + "\t\t" + RULE
    lines = [
        (
            "Displaying the results of --best-pop-test in the table below.  Shown "
            "are the chi-sq values derived from the autosome (not genome) only:"
        ),
        "",
        "",
        "Family\tMember\t" + "\t".join(best.populations) + "\t\tBEST",
        rule,
    ]
    for k, person in enumerate(best.individuals):
        cells = []
        for test in best.tests:
            chi = None if test is None else test.autosome_chi2()[k]
            cells.append("N/A" if chi is None else f"{chi:1.3f}")
        row = f"{person.fid}\t{person.iid}\t" + "\t".join(cells)
        lines.append(f"{row}\t\t{best.best(k)}")
    lines.append(rule)
    counts = (
        0 if t is None or t.autosome is None else t.autosome.snps for t in best.tests
    )
    lines.append("Number of SNPs\t\t" + "\t".join(str(c) for c in counts))
    means = (
        "N/A" if t is None or t.autosome is None else f"{t.autosome.mean_het:1.3f}"
        for t in best.tests
    )
    lines.append("Mean heterozyg\t\t" + "\t".join(means))
    lines.append("\t".join([RULE] * columns) + "\t")
    return "\n".join(lines) + "\n"


def write_best_pop_table(out: Path, best: BestPopTest) -> None:
    """`bestPopTest.txt`."""
    write_text(out / BEST_POP_TABLE, best_pop_text(best))
