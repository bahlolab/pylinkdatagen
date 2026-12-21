# Benchmarks against r997

`scripts/benchmark.py` measures `linkdatagen` against the Perl r997 on the same inputs, on the same machine, one after the other. You can run it on your own hardware, so you can check any timing for yourself.

## What you need

- A checkout of the repository and [uv](https://docs.astral.sh/uv/).
- podman or docker. r997 runs inside the oracle container.
- The oracle image. Build it once with `uv run scripts/oracle.py build`.
- The public test data. Fetch them once with `uv run scripts/fetch_data.py`. They go to `$PYLINKDATAGEN_CACHE` (default `~/.cache/pylinkdatagen`).

The `small` suite needs about 2 GB of free memory for each program, and about 1 GB of disk space in the output folder for each repeat. With the default three repeats it takes 5 to 10 minutes on a laptop.

## Running a suite

```sh
uv run scripts/benchmark.py run --suite small --out bench-small
uv run scripts/benchmark.py report bench-small
```

`run` writes `results.json` and `report.md` to the output folder, together with the folders of every run. `report` writes `report.md` again from `results.json`. The command exits with status 1 if a run failed or an output differs in a way that is not a known difference.

| Option | Meaning |
| --- | --- |
| `--suite` | The suite to run. The only suite is `small`. |
| `--out` | The folder for the runs and the results. |
| `--repeat` | How many times each program runs on each family (default 3). |
| `--engine` | `podman` or `docker` (default: podman if it is on the PATH, else docker). |
| `--memory` | A memory limit for the container, such as `8g` (default: none). |

## The small suite

The `small` suite runs the Illumina families A and T of Smith et al. (2011) on the 610 annotation. Each family runs through two programs:

- r997, the release that users run (`/opt/ldg/r997`), with `-data i -chip 2 -pop CEU -prog me,pl -MendelErrors removeSNPs`.
- `linkdatagen run --finalreport`, with the same pedigree and the same options. It reads the same annotation file.

Before the timed runs, the suite makes the annotation that both programs read. It runs `tests/oracle/exact_annot.pl` on the family's FinalReports, which removes the markers that `linkdatagen` drops and r997 keeps (entries 17 and 44 of [Differences from the Perl](divergences.md)). Both programs then bin the same markers. This step is not timed.

The two programs run alternately, so a change in the load of the machine affects both. Each repeat starts from an empty output folder.

## What is measured

For every run the report gives the wall time, the CPU time (user plus system) and the peak resident memory. For each family it gives the median and the range over the repeats, and the ratio of the medians, r997 over `linkdatagen`.

- `linkdatagen` runs as a child process. The numbers come from the operating system's account of that process, so they are measured in the same way on Linux and on macOS. They include the start of Python and the import of the packages.
- r997 runs under GNU `time -v` inside the container, so the start of the container is not in its numbers. The report also gives the time that an empty container takes to start, measured on its own, so that you can see what the container adds. On macOS and Windows, podman and docker run the container in a virtual machine, so r997 can run slower there than on Linux.
- The peak memory of r997 is the largest resident set of the Perl process. It is not a limit of the container unless you give `--memory`.

The timings depend on the machine, so the report records the host: the CPU model, the number of cores, the memory, the operating system, the file system of the output folder, the versions of Python, polars, numpy, cyvcf2 and `linkdatagen`, the git commit, the container engine and its version, the image digest and the memory limit. It also gives the SHA-256 of every input file.

## Output comparison

A fast result with wrong outputs does not count. For each family the suite runs `r997-tiebreak` once and compares its outputs with those of `linkdatagen`, file by file. `r997-tiebreak` is r997 with a fixed order for ties, so its outputs do not depend on the hash order of Perl.

r997 puts the last marker of each chromosome in a bin on its own, and `linkdatagen` does not (entry 4 of [Differences from the Perl](divergences.md)). This changes the selected markers and every file that holds them. For the comparison, the suite therefore runs `linkdatagen` once more, untimed, with the rule of r997 for the last marker. Every file of that run must then be the same as the file of `r997-tiebreak`, byte for byte. Only these files are exempt:

| Entry | Files | Check |
| --- | --- | --- |
| 45 | `genotypeCallRateHomHetMiss.txt` | none |
| 49 | `MendelErrorsPerSNP.txt`, `chrY_CallRatePerSample.txt` | none |
| 50 | `selectedSNPs.txt` | the same markers, in any order |
| 61 | the MERLIN `.in` scripts and READMEs | the same commands after the changes of entry 61 are undone |

The comparison gives one of three results:

- `same`: every file is the same.
- `exempt`: only exempt files differ. The report lists them with their entries.
- `UNEXPECTED`: a file is missing, a file is extra, or a file differs that is not exempt. The run counts as a failure.

The report also says how many files of the timed runs differ from `r997-tiebreak` because of entry 4. This number is for information only. It also gives a SHA-256 over the outputs of the timed `linkdatagen` runs for each family. Two machines must report the same digest.

## Adding a suite

A suite is a function in `scripts/benchmark.py` that returns a list of `Case` and is registered in `SUITES`. The functions that run and measure a case, compare outputs and write the report do not depend on the suite.
