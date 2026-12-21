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


def main() -> None:
    base = snps({"1": 30, "2": 20})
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
