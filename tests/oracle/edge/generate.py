"""Write the synthetic edge-case inputs under tests/oracle/edge/.

Run with `uv run python tests/oracle/edge/generate.py`. Every case is a folder with a
legacy Illumina annotation (`annot610.txt`), a pedigree (`fam.ped`), a sample list
(`fam.wsl`, one line per pedigree row naming its FinalReport or 0) and FinalReports.
The genotypes are made up from the SNP index, so no real data is involved. The
folders feed both r997 (`tests/oracle/scenarios.toml`) and `linkdatagen run`.
"""

import bz2
import gzip
import shutil
from collections.abc import Callable
from pathlib import Path

HERE = Path(__file__).parent
HEADER = (
    "Probe_set_ID\trs_name\tChrom\tStrand\tHapMapII_genetic_map_position\t"
    "physical_position_build37\tSNP_type\tallele_frequencies_CEU\tASW\tCHB\tCHD\t"
    "GIH\tJPT\tLWK\tMEX\tMKK\tTSI\tYRI"
)
NA = "\t".join(["NA"] * 10)
TYPES = ("A/G", "T/C", "A/C", "T/G")
PAIRS = (("A", "G"), ("A", "G"), ("A", "C"), ("A", "C"))
TRIO = "F\tP1\t0\t0\t1\t1\nF\tP2\t0\t0\t2\t1\nF\tC1\tP1\tP2\t1\t2\n"
ERROR_INDEX = 7
"""The SNP (by index in the whole annotation) where the child is not the parents' child."""


class Snp:
    def __init__(self, name: str, chrom: str, cm: str, pos: int, kind: int, freq: str):
        self.name, self.chrom, self.cm, self.pos = name, chrom, cm, pos
        self.kind, self.freq = kind, freq


def snps(shape: dict[str, int], step: float = 0.07) -> list[Snp]:
    """`shape` maps a chromosome to its SNP count; cM rises by `step`, 1 kb apart.

    A chromosome's last SNP sits 1 cM beyond the one before it, so it is alone in its bin
    and r997's own bin for the last SNP (entry 4) does not change what is selected.
    """
    found: list[Snp] = []
    for chrom, count in shape.items():
        for i in range(count):
            n = len(found)
            found.append(
                Snp(
                    f"rs{n + 1}",
                    chrom,
                    f"{step * (i + 1) + (1.0 if count > 1 and i == count - 1 else 0.0):.4f}",
                    1000 * (i + 1),
                    n % 4,
                    f"{0.2 + 0.1 * ((n * 7) % 6):.2f}",
                )
            )
    return found


def annotation(rows: list[Snp]) -> str:
    lines = [HEADER]
    for s in rows:
        lines.append(
            f"{s.name}\t{s.name}\t{s.chrom}\t*\t{s.cm}\t{s.pos}\t{TYPES[s.kind]}\t{s.freq}\t{NA}"
        )
    return "\n".join(lines) + "\n"


def trio_calls(rows: list[Snp]) -> dict[str, list[tuple[str, str]]]:
    """Mendel-consistent calls for P1, P2 and C1, except at ERROR_INDEX."""
    calls: dict[str, list[tuple[str, str]]] = {"P1": [], "P2": [], "C1": []}
    for n, s in enumerate(rows):
        a, b = PAIRS[s.kind]
        f = (n % 2, (n // 2) % 2)
        m = ((n // 3) % 2, (n // 5) % 2)
        c = (f[n % 2], m[(n // 2) % 2])
        if n == ERROR_INDEX:
            f, m, c = (0, 0), (0, 0), (1, 1)
        for who, pair in (("P1", f), ("P2", m), ("C1", c)):
            x, y = sorted(pair)
            calls[who].append(((a, b)[x], (a, b)[y]))
    return calls


def final_report(
    sample: str, rows: list[Snp], calls: list[tuple[str, str]], eol: str = "\n"
) -> str:
    out = ["[Header]", f"Num SNPs\t{len(rows)}", "[Data]"]
    out.append("Sample ID\tSNP Name\tAllele1 - Top\tAllele2 - Top")
    out += [
        f"{sample}\t{s.name}\t{x}\t{y}" for s, (x, y) in zip(rows, calls, strict=True)
    ]
    return eol.join(out) + eol


def write_case(
    name: str,
    rows: list[Snp],
    ped: str = TRIO,
    typed: tuple[str, ...] = ("P1", "P2", "C1"),
    tweak: Callable[[dict[str, bytes]], None] | None = None,
) -> None:
    """Write one case folder. `tweak` may change the files (name to bytes) first."""
    folder = HERE / name
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir()
    calls = trio_calls(rows)
    files: dict[str, bytes] = {
        "annot610.txt": annotation(rows).encode(),
        "fam.ped": ped.encode(),
    }
    people = [line.split("\t")[1] for line in ped.splitlines() if line]
    wsl = []
    for who in people:
        if who in typed:
            files[f"{who}.FinalReport.txt"] = final_report(
                who, rows, calls[who]
            ).encode()
            wsl.append(f"{who}.FinalReport.txt")
        else:
            wsl.append("0")
    files["fam.wsl"] = ("\n".join(wsl) + "\n").encode()
    if tweak:
        tweak(files)
    for fname, data in files.items():
        (folder / fname).write_bytes(data)


def crlf(*names: str) -> Callable[[dict[str, bytes]], None]:
    def apply(files: dict[str, bytes]) -> None:
        for n in names:
            files[n] = files[n].replace(b"\n", b"\r\n")

    return apply


def compress(
    opener: Callable[[bytes], bytes], suffix: str
) -> Callable[[dict[str, bytes]], None]:
    def apply(files: dict[str, bytes]) -> None:
        for n in [k for k in files if k.endswith(".FinalReport.txt")]:
            files[n + suffix] = opener(files.pop(n))
        files["fam.wsl"] = b"".join(
            (line + suffix if line != "0" else line).encode() + b"\n"
            for line in files["fam.wsl"].decode().split()
        )

    return apply


def gz(data: bytes) -> bytes:
    return gzip.compress(data, mtime=0)


def header_only(who: str) -> Callable[[dict[str, bytes]], None]:
    def apply(files: dict[str, bytes]) -> None:
        key = f"{who}.FinalReport.txt"
        files[key] = (
            b"[Header]\nNum SNPs\t0\n[Data]\nSample ID\tSNP Name\tAllele1 - Top\tAllele2 - Top\n"
        )

    return apply


def empty(name: str) -> Callable[[dict[str, bytes]], None]:
    def apply(files: dict[str, bytes]) -> None:
        files[name] = b""

    return apply


def all_missing(who: str, rows: list[Snp]) -> Callable[[dict[str, bytes]], None]:
    def apply(files: dict[str, bytes]) -> None:
        files[f"{who}.FinalReport.txt"] = final_report(
            who, rows, [("-", "-")] * len(rows)
        ).encode()

    return apply


def all_samples_missing(rows: list[Snp]) -> Callable[[dict[str, bytes]], None]:
    def apply(files: dict[str, bytes]) -> None:
        for who in ("P1", "P2", "C1"):
            all_missing(who, rows)(files)

    return apply


def header_line_only(name: str) -> Callable[[dict[str, bytes]], None]:
    def apply(files: dict[str, bytes]) -> None:
        files[name] = (HEADER + "\n").encode()

    return apply


def duplicate_report_row(files: dict[str, bytes]) -> None:
    lines = files["C1.FinalReport.txt"].decode().splitlines()
    lines.insert(8, lines[7])
    files["C1.FinalReport.txt"] = ("\n".join(lines) + "\n").encode()


def conflicting_report_row(files: dict[str, bytes]) -> None:
    lines = files["C1.FinalReport.txt"].decode().splitlines()
    first = lines[7].split("\t")
    first[2], first[3] = "G", "G"
    lines.insert(8, "\t".join(first))
    files["C1.FinalReport.txt"] = ("\n".join(lines) + "\n").encode()


def duplicate_annot_row(files: dict[str, bytes]) -> None:
    lines = files["annot610.txt"].decode().splitlines()
    fields = lines[10].split("\t")
    fields[4] = f"{float(fields[4]) + 0.01:.4f}"
    fields[5] = str(int(fields[5]) + 100)
    lines.insert(11, "\t".join(fields))
    files["annot610.txt"] = ("\n".join(lines) + "\n").encode()


def set_field(name: str, column: int, value: str) -> Callable[[dict[str, bytes]], None]:
    """Set one field (0-based column) of the annotation row of the SNP `name`."""

    def apply(files: dict[str, bytes]) -> None:
        rows = [
            line.split("\t") for line in files["annot610.txt"].decode().splitlines()
        ]
        for row in rows:
            if row[1] == name:
                row[column] = value
        files["annot610.txt"] = ("\n".join("\t".join(r) for r in rows) + "\n").encode()

    return apply


def set_calls(
    name: str, alleles: dict[str, tuple[str, str]]
) -> Callable[[dict[str, bytes]], None]:
    """Set the two alleles that each sample reports at the SNP `name`."""

    def apply(files: dict[str, bytes]) -> None:
        for who, (x, y) in alleles.items():
            key = f"{who}.FinalReport.txt"
            lines = files[key].decode().splitlines()
            files[key] = (
                "\n".join(
                    f"{who}\t{name}\t{x}\t{y}" if ln.split("\t")[1:2] == [name] else ln
                    for ln in lines
                )
                + "\n"
            ).encode()

    return apply


def both(
    *steps: Callable[[dict[str, bytes]], None],
) -> Callable[[dict[str, bytes]], None]:
    def apply(files: dict[str, bytes]) -> None:
        for step in steps:
            step(files)

    return apply


def x_genotypes(
    rows: list[Snp], spec: dict[str, str]
) -> Callable[[dict[str, bytes]], None]:
    """Give each person in `spec` one genotype (AA, AB or BB) at every X SNP.

    A is the first and B the second allele of the SNP's pair. Other SNPs keep the
    trio calls (P1's for anyone who is not P1, P2 or C1).
    """

    def apply(files: dict[str, bytes]) -> None:
        trio = trio_calls(rows)
        for who, pattern in spec.items():
            calls = list(trio.get(who, trio["P1"]))
            for i, s in enumerate(rows):
                if s.chrom == "X":
                    pair = PAIRS[s.kind]
                    calls[i] = (
                        pair["AB".index(pattern[0])],
                        pair["AB".index(pattern[1])],
                    )
            files[f"{who}.FinalReport.txt"] = final_report(who, rows, calls).encode()

    return apply


def rename_people(names: dict[str, str]) -> Callable[[dict[str, bytes]], None]:
    """Rename people in the pedigree, the sample list and the FinalReport file names."""

    def apply(files: dict[str, bytes]) -> None:
        for old, new in names.items():
            for key in [k for k in files if k.startswith(old + ".")]:
                files[new + key.removeprefix(old)] = files.pop(key)
            files["fam.ped"] = files["fam.ped"].replace(
                f"\t{old}\t".encode(), f"\t{new}\t".encode()
            )
            files["fam.wsl"] = files["fam.wsl"].replace(old.encode(), new.encode())

    return apply


def all_males(rows: list[Snp], het: str) -> Callable[[dict[str, bytes]], None]:
    """Six unrelated genotyped males M1 to M6; M1 is heterozygous at every X SNP."""

    def apply(files: dict[str, bytes]) -> None:
        files["fam.ped"] = "".join(
            f"F{i}\tM{i}\t0\t0\t1\t1\n" for i in range(1, 7)
        ).encode()
        files["fam.wsl"] = "".join(
            f"M{i}.FinalReport.txt\n" for i in range(1, 7)
        ).encode()
        for key in [k for k in files if k.endswith(".FinalReport.txt")]:
            del files[key]
        spec = {f"M{i}": "AA" for i in range(2, 7)} | {"M1": het}
        x_genotypes(rows, spec)(files)

    return apply


def rename_snps(names: dict[str, str]) -> Callable[[dict[str, bytes]], None]:
    """Rename SNPs in the annotation (both name columns) and in every FinalReport."""

    def apply(files: dict[str, bytes]) -> None:
        for key, data in list(files.items()):
            if key == "annot610.txt" or key.endswith(".FinalReport.txt"):
                rows = [ln.split("\t") for ln in data.decode().splitlines()]
                rows = [[names.get(f, f) for f in row] for row in rows]
                files[key] = ("\n".join("\t".join(r) for r in rows) + "\n").encode()

    return apply


def truncate_annotation_row(name: str, keep: int) -> Callable[[dict[str, bytes]], None]:
    """Cut the annotation row of the SNP `name` to its first `keep` fields."""

    def apply(files: dict[str, bytes]) -> None:
        rows = [ln.split("\t") for ln in files["annot610.txt"].decode().splitlines()]
        rows = [r[:keep] if r[1] == name else r for r in rows]
        files["annot610.txt"] = ("\n".join("\t".join(r) for r in rows) + "\n").encode()

    return apply


def other_snp_in_report(
    who: str, name: str, other: str
) -> Callable[[dict[str, bytes]], None]:
    """Report `other` (a SNP not in the annotation) in `who`'s FinalReport instead of `name`."""

    def apply(files: dict[str, bytes]) -> None:
        key = f"{who}.FinalReport.txt"
        files[key] = files[key].replace(f"\t{name}\t".encode(), f"\t{other}\t".encode())

    return apply


def two_samples_per_file(files: dict[str, bytes]) -> None:
    """Each FinalReport holds two samples, as a project export does: P1 and P2 in the
    first file, P2 and P1 in the second, C1 and P1 in the third."""
    rows = {
        w: files.pop(f"{w}.FinalReport.txt").decode().splitlines()
        for w in ("P1", "P2", "C1")
    }
    head = rows["P1"][:4]
    for name, pair in (("A", ("P1", "P2")), ("B", ("P2", "P1")), ("C", ("C1", "P1"))):
        body = rows[pair[0]][4:] + rows[pair[1]][4:]
        files[f"{name}.FinalReport.txt"] = ("\n".join(head + body) + "\n").encode()
    files["fam.wsl"] = b"A.FinalReport.txt\nB.FinalReport.txt\nC.FinalReport.txt\n"


def drop_report_rows(who: str, names: set[str]) -> Callable[[dict[str, bytes]], None]:
    """Leave the rows of the SNPs `names` out of `who`'s FinalReport."""

    def apply(files: dict[str, bytes]) -> None:
        key = f"{who}.FinalReport.txt"
        lines = files[key].decode().splitlines()
        keep = [ln for ln in lines if ln.split("\t")[1:2] not in [[n] for n in names]]
        files[key] = ("\n".join(keep) + "\n").encode()

    return apply


def divergence_cases(base: list[Snp]) -> None:
    """Inputs for the `div_*` scenarios, which show r997's side of the register."""
    # Chromosome 2 keeps one selected marker (first and last at once); 3 keeps two.
    ends = snps({"1": 30, "2": 2, "3": 4})
    write_case("div05_one_selected_marker", ends)
    header = "Family\tID\tFather\tMother\tSex\tAffected2\n"
    write_case("div19_header_with_digit", base, ped=header + TRIO)
    write_case("div31_frequency_out_of_range", base, tweak=set_field("rs5", 7, "1.50"))
    # rs5 is A/G. At rs6 only P1 reports alleles of the control type A/C; P2 and C1 report G.
    calls = set_calls("rs6", {"P1": ("A", "C"), "P2": ("G", "G"), "C1": ("A", "G")})
    write_case(
        "div32_snp_type_control", base, tweak=both(calls, set_field("rs6", 6, "A/C"))
    )
    write_case(
        "div32_unparsable_snp_type", base, tweak=both(calls, set_field("rs6", 6, "N/A"))
    )
    x_rows = snps({"1": 30, "X": 40})
    for name, sex, child in (
        ("div37_unknown_sex_child", "0", "AA"),
        ("div37_male_child_control", "1", "AA"),
        ("div38_unknown_sex_het_child", "0", "AB"),
        ("div38_female_het_child_control", "2", "AB"),
    ):
        ped = f"F\tP1\t0\t0\t1\t1\nF\tP2\t0\t0\t2\t1\nF\tC1\tP1\tP2\t{sex}\t2\n"
        spec = {"P1": "BB", "P2": "AA", "C1": child}
        write_case(name, x_rows, ped=ped, tweak=x_genotypes(x_rows, spec))
    write_case("div16_sex_check_stop", x_rows, tweak=all_males(x_rows, "AB"))
    write_case("div16_sex_check_control", x_rows, tweak=all_males(x_rows, "AA"))
    write_case("div33_crlf_sample_list", base, tweak=crlf("fam.wsl"))
    parents = (
        "F\tP1\t0\t0\t1\t1\nF\tP2\t0\t0\t2\t1\nF\tC1\tP1\t0\t1\t2\nF\tP1\t0\t0\t1\t1\n"
    )
    write_case(
        "div34_two_pedigree_errors",
        base,
        ped=parents,
        tweak=lambda files: files.update(
            {
                "fam.wsl": b"P1.FinalReport.txt\nP2.FinalReport.txt\nC1.FinalReport.txt\n0\n"
            }
        ),
    )
    stem = "div62_stem_with_space"
    write_case(stem, base, tweak=lambda f: f.update({"fam 1.ped": f.pop("fam.ped")}))
    write_case("div65_blank_pedigree_line", base, ped=TRIO + "\n")
    write_case(
        "div30_other_snp_in_report",
        base,
        tweak=both(
            other_snp_in_report("P1", "rs3", "rs901"),
            other_snp_in_report("C1", "rs5", "rs902"),
        ),
    )
    write_case("div46_two_samples_per_file", base, tweak=two_samples_per_file)
    missing = both(drop_report_rows("P1", {"rs3"}), drop_report_rows("C1", {"rs5"}))
    write_case("div30_missing_rows", base, tweak=missing)
    write_case(
        "div58_array_style_names",
        base,
        tweak=rename_snps({"rs5": "exm5", "rs6": "kgp6", "rs7": "1:7000"}),
    )
    write_case(
        "div66_short_annotation_row", base, tweak=truncate_annotation_row("rs12", 8)
    )
    long = {
        "P1": "LongSampleNameA1",
        "P2": "LongSampleNameA2",
        "C1": "LongSampleNameA3",
    }
    write_case("div71_long_names", base, tweak=rename_people(long))
    commas = {"C1": "C,1"}
    write_case("div71_name_with_comma", base, tweak=rename_people(commas))


def main() -> None:
    base = snps({"1": 30, "2": 20})
    divergence_cases(base)
    write_case("base", base)
    write_case("one_sample", base, ped="F\tP1\t0\t0\t1\t1\n", typed=("P1",))
    write_case("no_typed_parents", base, typed=("C1",))
    write_case("one_snp_chrom", snps({"1": 30, "2": 1}))
    write_case("empty_chrom", snps({"1": 30, "3": 20}))
    write_case("all_missing_child", base, tweak=all_missing("C1", base))
    write_case(
        "all_missing_all",
        base,
        tweak=all_samples_missing(base),
    )
    write_case(
        "crlf_calls",
        base,
        tweak=crlf("P1.FinalReport.txt", "P2.FinalReport.txt", "C1.FinalReport.txt"),
    )
    write_case("crlf_annot", base, tweak=crlf("annot610.txt"))
    write_case("crlf_ped", base, tweak=crlf("fam.ped"))
    write_case("gz_calls", base, tweak=compress(gz, ".gz"))
    write_case("bz2_calls", base, tweak=compress(bz2.compress, ".bz2"))
    write_case("dup_report_same", base, tweak=duplicate_report_row)
    write_case("dup_report_conflict", base, tweak=conflicting_report_row)
    write_case("dup_annot", base, tweak=duplicate_annot_row)
    write_case("header_only_report", base, tweak=header_only("C1"))
    write_case("empty_report", base, tweak=empty("C1.FinalReport.txt"))
    write_case("empty_annot", base, tweak=empty("annot610.txt"))
    write_case(
        "header_only_annot",
        base,
        tweak=header_line_only("annot610.txt"),
    )
    write_case("empty_ped", base, tweak=empty("fam.ped"))
    write_case("equal_cm_bins", snps({"1": 30, "2": 20}, step=0.1))


if __name__ == "__main__":
    main()
