"""MERLIN input files: r997's `-prog me` (linkdatagen.pl L5143-5589).

Allele 1 is allele A. `r997=True` reproduces bug 5 (first marker compared with the
last when numbering repeated positions) for the oracle tests only.
"""

import itertools
import re
from collections.abc import Callable, Sequence
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import X_CHROMOSOME
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.output import write_lines, write_text
from pylinkdatagen.tables import tab_terminated
from pylinkdatagen.writers.common import (
    LinkageData,
    allele_one_frequency,
    individual_calls,
)

# Printed call by code + 1 (missing, AA, AB, BB).
CALL_TEXT = np.array(["0/0\t", "1/1\t", "1/2\t", "2/2\t"])

ANALYSIS_OPTIONS = (
    " --smallswap --megabytes:9999 --founders --grid 0.3 --pairs --ibd --extended"
    " --best --exp --model param.tbl --pdf --tabulate"
)

PARAM_EXAMPLES = (
    "Disease\t0.001\t0.0001,1.0,1.0\tRare_dominant\n\n"
    "Disease\t0.001\t0.0001,0.0001,1.0\tRare_recessive\n\n"
)

PARAM_FIELDS = (
    'The second value, "0.001", is the disease allele frequency in the general '
    "population.\n"
    "The next set of values are the penetrances of the disease for carrying 0, 1 or 2 "
    "copies of the disease allele.\n"
    "That is, the penetrances of the disease for being homozygous (wildtype), "
    "heterozygous, or homozygous (disease allele).\n"
    "The final value is simply a name for your disease model.\n\n"
)

PATH_NOTE = (
    "The scripts run merlin, minx and pedwipe from inside a subfolder, so the folder "
    "that holds them must be on your PATH by its full name (for example "
    '/home/you/merlin/executables), not through "." or a relative name such as '
    '"../merlin". Otherwise the error check stops with "command not found".\n'
)
PASTE_NOTE = (
    'The "-e" makes a script stop at the first command that fails, for example when "'
    'param.tbl" is missing.\n'
    "The lines also work when pasted into sh, bash, zsh, csh or tcsh, but then "
    "nothing stops after a failure.\n" + PATH_NOTE + "\n"
)
# Replaces r997's advice to paste the lines of the scripts (divergence 61).
GENOME_NOTE = (
    'Run it as "bash -e merlin_genome_*.in", so that it stops at the first command '
    'that fails, for example when "param.tbl" is missing.\n' + PATH_NOTE
)
R997_PASTE_NOTE = (
    "Alternatively, you can try copying and pasting the lines of the *.in files to run "
    "MERLIN.\n\n"
)
R997_RUN_ADVICE = 'you might try typing "bash merlin_*.in" '
RUN_ADVICE = 'you might try typing "bash -e merlin_*.in" '


def r997_readme(text: str) -> str:
    """A port README with r997's sentences on running the scripts put back."""
    return (
        text.replace(PASTE_NOTE, R997_PASTE_NOTE)
        .replace(RUN_ADVICE, R997_RUN_ADVICE)
        .replace(GENOME_NOTE, "")
    )


def check_lines(script: str) -> list[str]:
    """The error check and pedwipe lines with the port's `(cd ...)` undone (div. 61).

    A line counts by the command it starts with, not by names it holds.
    """
    found: list[str] = []
    for line in script.splitlines():
        if line.startswith("(cd "):
            plain = re.sub(r"^\(cd \S+ && ", "", line).removesuffix(")")
            found += plain.replace("../", "").split(" && ")
        elif line.startswith("pedwipe ") or (
            line.startswith(("merlin ", "minx ")) and line.endswith(" --error")
        ):
            found.append(line)
    return found


def move_lines(script: str) -> list[str]:
    """The commands that move pedwipe's output into place, as r997 writes them."""
    plain = (re.sub(r"wipe_[^/\s]+/", "", line) for line in script.splitlines())
    return [line for line in plain if line.startswith("mv wiped.")]


def mentions(text: str, part: str, stem: str) -> bool:
    """Whether `text` names a file of a genome half: `merlin_<part>_[wiped_]<stem>`."""
    return any(
        name in text
        for name in (f"merlin_{part}_{stem}.", f"merlin_{part}_wiped_{stem}.")
    )


def without_missing_parts(r997_script: str, port_script: str, stem: str) -> str:
    """r997's genome script without the halves that the port left out (divergence 63)."""
    kept = []
    for line in r997_script.splitlines():
        parts = [p for p in HALVES if mentions(line, p, stem)]
        if all(mentions(port_script, p, stem) for p in parts):
            kept.append(line)
    return "\n".join(kept) + "\n"


def analysis_lines(script: str) -> list[str]:
    """The lines of a script that run the parametric analysis, in order."""
    return [line for line in script.splitlines() if "--model param.tbl" in line]


def is_genome_script(name: str) -> bool:
    return Path(name).name.startswith("merlin_genome_")


HALVES = ("autosome", "X")


def halves_in(script: str, stem: str) -> tuple[str, ...]:
    """The genome halves a script runs, by the data file names it uses."""
    return tuple(part for part in HALVES if mentions(script, part, stem))


def script_difference(
    r997_script: str, port_script: str, halves: Sequence[str] | None, stem: str
) -> str | None:
    """What differs between an r997 script and the port's, or None if only divergence 61.

    `halves` is None for a chromosome script, else the halves holding a marker, which
    the port's script must run exactly (divergence 63).
    """
    if halves is not None and halves_in(port_script, stem) != tuple(halves):
        return f"genome halves {halves_in(port_script, stem)} but markers in {tuple(halves)}"
    theirs = without_missing_parts(r997_script, port_script, stem)
    if not analysis_lines(theirs) or analysis_lines(port_script) != analysis_lines(
        theirs
    ):
        return "analysis lines differ"
    if check_lines(port_script) != check_lines(theirs):
        return "error check lines differ"
    if move_lines(port_script) != move_lines(theirs):
        return "mv lines differ"
    return None


def left_out_halves(r997_script: str, port_script: str, stem: str) -> tuple[str, ...]:
    """The halves in r997's genome script that the port's script leaves out."""
    kept = halves_in(port_script, stem)
    return tuple(part for part in halves_in(r997_script, stem) if part not in kept)


README = (
    "This folder contains most of the files required to run MERLIN.\n"
    "Please refer to the MERLIN tutorial if you are not familiar with using MERLIN or "
    "linkage analysis:\n"
    "http://www.sph.umich.edu/csg/abecasis/merlin/tour/linkage.html\n\n"
    "***  Before continuing, you should make a param.tbl file (see below).  ***\n\n"
    "The files in this folder include merlin_*.ped|dat|freq|map|in files.\n"
    "There is a set of each files for each chromosome (1 to 22, and X).\n"
    "You can use these files to perform linkage analysis on individual chromosomes.\n"
    "There is also a set of merlin_genome_*.ped|dat|freq|map|in files in the "
    '"genome" folder.\n\n'
    "The *.in files are scripts that contain all the commands required to run MERLIN.\n"
    'If you are using a UNIX-based system, you might try typing "bash -e merlin_*.in" '
    "filling in * as necessary.\n"
    + PASTE_NOTE
    + "To use our *.in scripts, it is necessary for you to create a file called "
    '"param.tbl" that is required by MERLIN.\n'
    "This file describes the disease model (dominant, recessive etc...) that you are "
    "testing for linkage in your dataset.\n"
    'In the simplest form, the "param.tbl" file consists of a single line. Two '
    "examples are given below that you may use:\n\n"
    + PARAM_EXAMPLES
    + 'The first value "Disease" is required to match up with the  "Affection '
    'Status" column in the *.ped files, as indicated by the *.dat files.\n'
    + PARAM_FIELDS
    + "***  If you wish to try different models (dominant, recessive etc...) then do "
    "NOT repeatedly run the *.in files.  ***\n\n"
    "Doing so will re-run the error detection option (--error) of MERLIN which is not "
    "desirable.\n\n"
    "Beginners should create different folders of *.ped|dat|freq|map|in files "
    "generated by LINKDATAGEN for each disease model tested.\n"
    "Experienced/advanced users should run MERLIN once with the --error option, and "
    "then subsequently without this option.\n\n"
    'Alternatively (and better still), the "param.tbl" file need not be a single '
    "line; alternative models can be included on separate lines.\n\n"
    "If at all unsure, then re-run LINKDATAGEN to create a new folder of MERLIN input "
    "files each time you wish to test a different model.\n"
)

GENOME_README = (
    'Remember to create a "param.tbl" file prior to running the merlin_genome_*.in '
    "script.\n"
    "In the simplest form it consists of a single line.  Two examples are given below "
    "that you may use:\n\n"
    + PARAM_EXAMPLES
    + 'The first value "Disease" is required to match up with the "Affection '
    'Status" column in the *.ped files, as indicated by the *.dat files.\n'
    + PARAM_FIELDS
    + "There are two different *.dat files in this folder.  This is because the X "
    "chromosome data is analysed separately with MINX, rather than MERLIN.\n"
    'Once you have created a "param.tbl" file you should be able to run the '
    "merlin_genome_*.in script.\n" + GENOME_NOTE + "\n"
    "***  If you wish to try different models (dominant, recessive etc...) then do "
    "NOT repeatedly run the *.in file.  ***\n\n"
    "Doing so will re-run the error detection option (--error) of MERLIN which is not "
    "desirable.\n"
    "See the README.txt file in the above folder.\n"
)


def chromosomes_with_markers(data: LinkageData) -> tuple[int, ...]:
    return tuple(c for c in data.chromosomes if len(data.slot_rows(c)))


def chromosomes_without_markers(data: LinkageData) -> tuple[int, ...]:
    """Chromosomes asked for or written that get no MERLIN files (divergence 64)."""
    have = chromosomes_with_markers(data)
    return tuple(sorted(c for c in {*data.chromosomes, *data.wanted} if c not in have))


def chromosome_label(chrom: int) -> str:
    return "X" if chrom == X_CHROMOSOME else str(chrom)


def remove_stale_files(
    directory: Path, data: LinkageData, written: Sequence[int]
) -> None:
    """Delete the input files of an earlier run for each asked chromosome not written.

    Chromosomes that `--regions` does not name are left alone, so one task for each
    chromosome can share a folder. MERLIN's own results (`.out`, `.err`, tables,
    `wipe_*` folders) stay.
    """
    for chrom in data.asked:
        if chrom in written:
            continue
        for ext in ("ped", "dat", "map", "freq", "in"):
            merlin_path(directory, chrom, data.stem, ext).unlink(missing_ok=True)


def empty_chromosome_warning(data: LinkageData, programs: str = "MERLIN") -> str | None:
    """One warning naming the chromosomes left out of the files of `programs`, or None."""
    names = [chromosome_label(c) for c in chromosomes_without_markers(data)]
    if not names:
        return None
    if len(names) == 1:
        return (
            f"no marker was selected on chromosome {names[0]}, "
            f"so its {programs} files were not written"
        )
    listed = ", ".join(names[:-1]) + f" and {names[-1]}"
    return (
        f"no marker was selected on chromosomes {listed}, "
        f"so their {programs} files were not written"
    )


def write_merlin(directory: Path, data: LinkageData, r997: bool = False) -> None:
    """Write the MERLIN files into `directory` and `directory/genome`.

    A chromosome with no selected marker gets no files of its own, and the files of an
    earlier run for any chromosome not written are removed (divergence 64). `r997` writes them as r997 does.
    """
    genome = directory / "genome"
    genome.mkdir(parents=True, exist_ok=True)
    marked = chromosomes_with_markers(data)
    written = data.chromosomes if r997 else marked
    if not r997:
        remove_stale_files(directory, data, written)
    write_pedigrees(directory, data, written)
    write_maps(directory, data, written, r997)
    write_frequencies(directory, data, written)
    write_data_files(directory, data, written)
    write_run_scripts(directory, written, data.stem, marked)
    write_text(directory / "README.txt", README)
    write_text(genome / "README.txt", GENOME_README)


def merlin_name(part: int | str, stem: str) -> str:
    return f"merlin_{part}_{stem}"


def merlin_path(directory: Path, part: int | str, stem: str, ext: str) -> Path:
    """A MERLIN file: per-chromosome files at the top, genome-wide ones in `genome/`."""
    where = directory if isinstance(part, int) else directory / "genome"
    return where / f"{merlin_name(part, stem)}.{ext}"


def ped_line(fields: Sequence[object], calls: str, affection_last: bool) -> str:
    """A `.ped` line. `affection_last` puts affection after the calls, with no tab."""
    if affection_last:
        return tab_terminated(fields[:5]) + calls + f"{fields[5]}"
    return tab_terminated(fields) + calls


def write_pedigrees(directory: Path, data: LinkageData, written: Sequence[int]) -> None:
    """`.ped` files: affection last per chromosome, first in the genome file (as `.dat`).

    Only the chromosomes in `written` get a file of their own.
    """
    fields = data.pedigree.rows()
    parts = [(chrom, data.slot_rows(chrom), True) for chrom in written]
    for part, rows, affection_last in [*parts, ("genome", data.written_rows(), False)]:
        calls = individual_calls(data, rows, CALL_TEXT)
        write_lines(
            merlin_path(directory, part, data.stem, "ped"),
            (
                ped_line(row, text, affection_last)
                for row, text in zip(fields, calls, strict=True)
            ),
        )


MAP_HEADER = "CHROMOSOME\tMARKER\tPOSITION\n"
# MERLIN's own names; it reads the columns by place: average, female, male.
SEX_MAP_HEADER = "CHROMOSOME\tMARKER_NAME\tSEX_AVERAGED_POS\tFEMALE_POS\tMALE_POS\n"


def map_positions(cm: list[float], r997: bool = False) -> list[str]:
    """Positions as `%1.4f`, repeats get a counter (`12.34560001`). `r997`: bug 5."""
    texts = []
    repeat = 0
    for j, value in enumerate(cm):
        if j > 0:
            previous: float | None = cm[j - 1]
        else:
            previous = cm[-1] if r997 else None
        if previous is not None and value == previous:
            repeat += 1
            texts.append(f"{value:.4f}{repeat:04d}")
        else:
            repeat = 0
            texts.append(f"{value:.4f}")
    return texts


MAX_REPEATS = 9999


def written_positions(
    values: Sequence[float], names: Sequence[str], column: str
) -> list[str]:
    """Positions as `%1.4f` that strictly increase as written.

    A value whose four-decimal text equals the one before gets a counter that goes on
    for as long as that text stays the same (`12.3456`, `12.34560001`, `12.34560002`),
    because MERLIN reads equal neighbours as no recombination. More than 9,999 repeats
    stop the run, naming the marker.
    """
    texts: list[str] = []
    base = None
    repeat = 0
    for value, name in zip(values, names, strict=True):
        text = f"{value:.4f}"
        repeat = repeat + 1 if text == base else 0
        base = text
        if repeat > MAX_REPEATS:
            raise InputError(
                f"marker {name} is the {repeat + 1}th marker in a row at {text} cM in "
                f"{column}, more than the {MAX_REPEATS} that the MERLIN map can keep apart"
            )
        texts.append(f"{text}{repeat:04d}" if repeat else text)
    written = [float(t) for t in texts]
    if any(a >= b for a, b in itertools.pairwise(written)):
        raise InputError(f"{column} positions do not increase as written in the map")
    return texts


def sex_positions(markers: pl.DataFrame) -> list[tuple[str, str]]:
    """Female and male positions as written, strictly increasing along the chromosome.
    `marker_fields` has set X."""
    names = markers["name"].to_list()
    female = written_positions(markers["cm_female"].to_list(), names, "cm_female")
    male = written_positions(markers["cm_male"].to_list(), names, "cm_male")
    return list(zip(female, male, strict=True))


def map_lines(data: LinkageData, chrom: int, r997: bool) -> list[str]:
    """One chromosome's `.map` lines: annotated chromosome, marker, position.

    With `data.sex_map`, each line ends with the female and male positions.
    """
    markers = data.slot_markers(chrom)
    positions = map_positions(markers["cm"].to_list(), r997)
    extra = (
        [f"\t{f}\t{m}" for f, m in sex_positions(markers)]
        if data.sex_map
        else [""] * len(positions)
    )
    return [
        f"{c}\t{name}\t{position}{more}\n"
        for c, name, position, more in zip(
            markers["chrom"], markers["name"], positions, extra, strict=True
        )
    ]


def write_parts(
    directory: Path,
    data: LinkageData,
    ext: str,
    written: Sequence[int],
    lines: Callable[[int], list[str]],
    header: str = "",
) -> None:
    """Per-chromosome files of `lines`, then a genome file (written even if empty).

    Only the chromosomes in `written` get a file of their own (divergence 64).
    """
    genome = []
    for chrom in data.chromosomes:
        part = lines(chrom)
        if chrom in written:
            path = merlin_path(directory, chrom, data.stem, ext)
            write_lines(path, part, header=header, terminator="")
        genome += part
    path = merlin_path(directory, "genome", data.stem, ext)
    write_lines(path, genome, header=header, terminator="")


def write_maps(
    directory: Path, data: LinkageData, written: Sequence[int], r997: bool = False
) -> None:
    write_parts(
        directory,
        data,
        "map",
        written,
        lambda chrom: map_lines(data, chrom, r997),
        header=SEX_MAP_HEADER if data.sex_map else MAP_HEADER,
    )


def allele_frequencies(freq: np.ndarray, freq_allele: str) -> tuple[np.ndarray, ...]:
    """Allele 1 (A) and 2 (B) frequencies plus 0.001, so frequency 0 stays usable."""
    one = allele_one_frequency(freq, freq_allele)
    two = allele_one_frequency(freq, "B" if freq_allele == "A" else "A")
    return one + 0.001, two + 0.001


def frequency_lines(data: LinkageData, chrom: int) -> list[str]:
    """One chromosome's `.freq` lines: an `M` and an `F` line per marker."""
    markers = data.slot_markers(chrom)
    first, second = allele_frequencies(markers["freq"].to_numpy(), data.freq_allele)
    return [
        f"M {name}\nF {p:.3f} {q:.3f}\n"
        for name, p, q in zip(markers["name"], first, second, strict=True)
    ]


def write_frequencies(
    directory: Path, data: LinkageData, written: Sequence[int]
) -> None:
    write_parts(
        directory, data, "freq", written, lambda chrom: frequency_lines(data, chrom)
    )


def write_data_files(
    directory: Path, data: LinkageData, written: Sequence[int]
) -> None:
    """`.dat` files per chromosome, and genome ones that skip (`S2`) the other half."""
    autosome = ["A Disease\n"]
    x = ["A Disease\n"]
    for chrom in data.chromosomes:
        names = data.slot_markers(chrom)["name"].to_list()
        marked = [f"M {name}\n" for name in names]
        skipped = [f"S2 {name}\n" for name in names]
        if chrom in written:
            write_lines(
                merlin_path(directory, chrom, data.stem, "dat"),
                [*marked, "A disease\n"],
                terminator="",
            )
        autosome += skipped if chrom == X_CHROMOSOME else marked
        x += marked if chrom == X_CHROMOSOME else skipped
    write_lines(
        merlin_path(directory, "autosome", data.stem, "dat"), autosome, terminator=""
    )
    write_lines(merlin_path(directory, "X", data.stem, "dat"), x, terminator="")


def wipe_folder(name: str) -> str:
    return f"wipe_{name}"


def start_commands(folder: str) -> str:
    """Stop without `param.tbl`, then make an empty private folder for pedwipe.

    Private because pedwipe always writes `wiped.*` and MERLIN reads any `param.tbl`
    in its working folder even without `--model`. Valid in sh, bash, zsh, csh, tcsh.
    """
    return f"ls param.tbl > /dev/null\nrm -rf {folder}\nmkdir {folder}\n"


def check_command(program: str, files: dict[str, str], prefix: str, folder: str) -> str:
    """The error check and pedwipe in `folder`. `files` maps `d`, `p`, `f`, `m` to names."""
    inputs = " ".join(f"-{option} ../{name}" for option, name in files.items())
    return (
        f"(cd {folder} && {program} {inputs} --prefix ../{prefix} --error "
        f"&& pedwipe -d ../{files['d']} -p ../{files['p']} -e ../{prefix}.err)\n"
    )


def chromosome_script(chrom: int, stem: str) -> str:
    """A chromosome's `.in` script: error check, pedwipe, then the analysis."""
    program = "minx" if chrom == X_CHROMOSOME else "merlin"
    base = merlin_name(chrom, stem)
    files = {
        "d": f"{base}.dat",
        "p": f"{base}.ped",
        "f": f"{base}.freq",
        "m": f"{base}.map",
    }
    inputs = f"-d {base}.dat -p {base}.ped -f {base}.freq -m {base}.map"
    folder = wipe_folder(base)
    return (
        start_commands(folder)
        + check_command(program, files, base, folder)
        + f"mv {folder}/wiped.dat {base}.dat\n"
        + f"mv {folder}/wiped.ped {base}.ped\n"
        + f"rm -r {folder}\n"
        + f"{program} {inputs}{ANALYSIS_OPTIONS} --prefix {base}> {base}.out\n"
    )


def has_markers(part: str, chromosomes: Sequence[int]) -> bool:
    """Whether a genome data file (`autosome` or `X`) holds a marker."""
    if part == "X":
        return X_CHROMOSOME in chromosomes
    return any(chrom != X_CHROMOSOME for chrom in chromosomes)


def genome_halves(marked: Sequence[int] | None) -> tuple[str, ...]:
    """The halves (`autosome`, `X`) a genome script runs, given the marked chromosomes."""
    halves = ("autosome", "X")
    if not marked:
        return halves
    return tuple(part for part in halves if has_markers(part, marked))


def dat_halves(genome_folder: Path, stem: str) -> tuple[str, ...]:
    """The halves whose genome `.dat` file has a marker line, from the files written."""
    found = []
    for part in HALVES:
        path = genome_folder / f"merlin_{part}_{stem}.dat"
        if path.exists() and any(
            line.startswith("M ") for line in path.read_text().splitlines()
        ):
            found.append(part)
    return tuple(found) if found else HALVES


def script_stem(name: str) -> str:
    """The pedigree stem in a script's file name, `merlin_<part>_<stem>.in`."""
    return Path(name).stem.split("_", 2)[2]


def genome_script(stem: str, marked: Sequence[int] | None = None) -> str:
    """The genome `.in` script: MERLIN on the autosomes and MINX on X.

    A half with no marker in `marked` is left out, because MERLIN and MINX stop on it
    and `bash -e` would skip the other (divergence 63). With none marked, both run.
    """
    genome = merlin_name("genome", stem)
    shared = f"-f {genome}.freq -m {genome}.map"
    folder = wipe_folder(genome)
    checks, analyses = [], []
    for program, part in (("merlin", "autosome"), ("minx", "X")):
        if part not in genome_halves(marked):
            continue
        base = merlin_name(part, stem)
        wiped = merlin_name(f"{part}_wiped", stem)
        files = {
            "d": f"{base}.dat",
            "p": f"{genome}.ped",
            "f": f"{genome}.freq",
            "m": f"{genome}.map",
        }
        checks += [
            check_command(program, files, base, folder),
            f"mv {folder}/wiped.dat {wiped}.dat\n",
            f"mv {folder}/wiped.ped {wiped}.ped\n",
        ]
        analyses.append(
            f"{program} -d {wiped}.dat -p {wiped}.ped {shared}{ANALYSIS_OPTIONS} "
            f"--prefix {base} > {base}.out\n"
        )
    return "".join([start_commands(folder), *checks, f"rm -r {folder}\n", *analyses])


def write_run_scripts(
    directory: Path, chromosomes: tuple[int, ...], stem: str, marked: tuple[int, ...]
) -> None:
    for chrom in chromosomes:
        write_text(
            merlin_path(directory, chrom, stem, "in"), chromosome_script(chrom, stem)
        )
    write_text(
        merlin_path(directory, "genome", stem, "in"), genome_script(stem, marked)
    )
