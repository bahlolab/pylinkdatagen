# Benchmarks against r997

`scripts/benchmark.py` measures `linkdatagen` against the Perl r997 on the same inputs, on the same machine, one after the other. You can run it on your own hardware, so you can check any timing for yourself.

## What you need

- A checkout of the repository and [uv](https://docs.astral.sh/uv/).
- podman. r997 runs inside the oracle container, and `scripts/oracle.py` builds and runs it with podman.
- The oracle image. Build it once with `uv run scripts/oracle.py build`. The image must be built for the CPU of your machine. If it is built for another CPU, the run stops, because r997 then runs under emulation and its times are too long.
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
| `--suite` | The suite to run: `small` or `vcf`. |
| `--out` | The folder for the runs and the results. |
| `--repeat` | How many times each program runs on each family, at least 1 (default 3). |
| `--memory` | A memory limit for the container, such as `8g` (default: none). |

## The small suite

The `small` suite runs the Illumina families A and T of Smith et al. (2011) on the 610 annotation. Each family runs through two programs:

- r997, the release that users run (`/opt/ldg/r997`), with `-data i -chip 2 -pop CEU -prog me,pl -MendelErrors removeSNPs`.
- `linkdatagen run --finalreport`, with the same pedigree and the same options. It reads the same annotation file.

Before the timed runs, the suite makes the annotation that both programs read. It runs `tests/oracle/exact_annot.pl` on the family's FinalReports, which removes the markers that `linkdatagen` drops and r997 keeps (entries 17 and 44 of [Differences from the Perl](divergences.md)). Both programs then bin the same markers. This step is not timed.

The two programs run alternately, so a change in the load of the machine affects both. Each repeat starts from an empty output folder.

## The vcf suite

The `vcf` suite runs chromosomes 22 and X of the 1000 Genomes CEU trio (NA12891, NA12892 and NA12878) on hg19, through the two VCF readers:

- r997 runs `vcf2linkdatagen.pl -vc ug` and then `linkdatagen.pl -data m -chip 1 -pop CEU -prog me,pl -binsize 0.3 -MendelErrors removeSNPs`, with its annotation in its own format. Both steps are timed and their times are added; the memory is the larger of the two. Between them, `scripts/oracle_vcf.py recode` exchanges the genotype codes at the markers where the reader and the run annotation order the alleles differently. It runs on the host and is not timed.
- `linkdatagen run --vcf` reads the same three VCFs, one `--vcf` option for each file, with the rows of the GRCh37 release annotation on chromosomes 22 and X, `--regions 22,X` and `--sex-check off`.

r997 reads the VCFs as plain text, because its gzip reader stops after the first block of a bgzip file. The suite makes the plain copies before the timed steps. The two programs read the same markers on the same two chromosomes: `linkdatagen` reads a copy of the release annotation that holds only the rows of chromosomes 22 and X (every header line and every row kept as it was), and r997 reads an annotation that `scripts/oracle_vcf.py annot` makes from the release annotation for the same chromosomes.

### Preparing the inputs

The VCFs come from public reads, and making them takes much longer than the suite, so a separate command does it once and keeps the result in `$PYLINKDATAGEN_CACHE/benchmark/vcf`:

```sh
uv run scripts/benchmark.py prepare --suite vcf
```

You need samtools, bcftools (which brings bgzip and tabix with htslib), curl and uv on the `PATH`. The command does these steps and skips any that are already done:

1. It downloads the GRCh37 release annotation with `linkdatagen annot fetch`, which checks its SHA-256. Use `--annot-release TAG` to name the release.
2. It downloads the hs37d5 reference (about 0.9 GB) from the 1000 Genomes server, and checks the size and the SHA-256 of the FASTA, its index and its gzip index. The values are in `scripts/benchmark.py`; the server does not publish them.
3. It writes the annotations of r997, the call targets, and the copy of the release annotation cut to chromosomes 22 and X (the markers of the annotation on those chromosomes).
4. For each of the three people it takes chromosomes 22 and X of the public high-coverage BAM file from the 1000 Genomes copy on Amazon S3, one window of 5 Mb at a time, four windows at a time. It checks the contig names and lengths against the reference. For each window that holds a target site, it reads every read that overlaps the window (five tries), calls the window's target sites with `bcftools mpileup -I` and `bcftools call -m -a GQ`, as `scripts/annotation/hg19_trio_calls.sbatch` does, and deletes the window's BAM. A window without a target site is not read. Each site is called in the one window that holds it, from all the reads that overlap it.
5. It joins the window calls with `bcftools concat` and writes one VCF with `chr` contigs for each person. A window whose call is finished stays on disk, so a run that stopped goes on where it was.

The BAM files of a person are never on the disk as a whole: the disk holds at most four window BAMs. One window (chromosome 22, 20,000,000 to 24,999,999, NA12891) was 371 MB (370,641,063 bytes, 1,075,558 reads) and took 41 seconds to read on one connection, so four windows hold about 1.5 GB. The download size is the same as for whole BAM files. Windows of another place have another size.

The preparation writes `request.json` in its folder, with the test regions and the SHA-256 of the release annotation. A later preparation in a folder that holds files of another request, or files with no `request.json`, stops with a message and deletes nothing: delete the folder or use another cache folder. A preparation that stops leaves no `prepared.json`, so the suite does not run on half-made inputs.

To test the preparation and the suite on a few megabytes of reads, add `--test-region CONTIG:START-END` (repeatable, chromosome 22 or X) and use a cache folder of its own, so that the small input never sits where the full suite looks for it:

```sh
export PYLINKDATAGEN_CACHE=$PWD/bench-cache
uv run scripts/benchmark.py prepare --suite vcf \
    --test-region 22:20000000-20050000 --test-region X:20000000-20050000
uv run scripts/benchmark.py run --suite vcf --repeat 1 --out bench-vcf-test
```

With these two regions the VCFs hold 280 markers for each person. This test mode still downloads the hs37d5 reference (0.9 GB) and the release annotation (0.7 GB). The report names the case `ceu_trio_test_regions`, and its times say nothing of the full suite.

The preparation needs a stable network connection, and its time depends on the network. It took 28 minutes in each of two runs on the machine of the [results](#results) below. The BAM files have no checksum in the script. The report prints, for each VCF, the SHA-256 of its records without the header, because the header holds paths and a date. Two preparations on one machine gave the same values.

### Running the suite

```sh
uv run scripts/benchmark.py run --suite vcf --out bench-vcf
```

The suite needs podman and the oracle image, as the `small` suite does, but not the data of `scripts/fetch_data.py`. The comparison of the outputs differs from the one of the `small` suite, as the next section says. The time and memory depend on the machine; the report records them for your run.

## What is measured

For every run the report gives the wall time, the CPU time (user plus system) and the peak resident memory. For each family it gives the median and the range over the repeats, and the ratio of the medians, r997 over `linkdatagen`.

- `linkdatagen` runs as a child process. The numbers come from the operating system's account of that process, so they are measured in the same way on Linux and on macOS. They include the start of Python and the import of the packages.
- r997 runs under GNU `time -v` inside the container, so the start of the container is not in its numbers. The report also gives the time that an empty container takes to start, measured on its own, so that you can see what the container adds. On macOS and Windows, podman runs the container in a virtual machine, so r997 can run slower there than on Linux.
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

### The vcf suite

The two programs do not read a VCF in the same way, so their outputs are not byte for byte the same. `linkdatagen` calls a few hundred markers that r997 skips because their mapping quality is below 10 (entry 40), and r997 calls a few markers with an allele that the annotation does not have (entry 20). The suite therefore does this, in an untimed step:

- `scripts/hg19_reader_compare.py` compares the genotypes of the two readers at every marker and writes `readers.md` and `details.tsv`. The run fails if r997 loses calls at its heterozygote lookup.
- `scripts/oracle_vcf.py compare` compares the outputs of `r997-tiebreak` with those of `linkdatagen` file by file and writes `outputs.txt`. The report counts its lines (same, same after normalising, known divergence, DIFF). A DIFF is expected where the called markers differ, so the count does not decide the result.

The files are in the `reports` folder of the output folder. The report also gives a SHA-256 over the outputs of the timed `linkdatagen` runs.

## Results

These are the results of one machine, as an example of a report. Run the suites on your machine for numbers that apply to it.

- Host: Apple M4, 10 cores, 24 GiB memory, macOS (Darwin 25.6.0, arm64), APFS.
- Container: podman 5.6.2, the oracle image built for arm64, no memory limit. An empty container started in 0.2 to 0.5 s.
- Software: Python 3.12.11, polars 2.2.0, numpy 2.5.5, cyvcf2 0.35.1, `linkdatagen` 0.3.0 at commits `5d11c62` (`vcf`) and `eff595c` (`small`), 22 December 2026.

Each cell is the median of three repeats, with the range in brackets. The ratio is r997 over `linkdatagen`, so a ratio above 1 means that `linkdatagen` needed less.

| Suite | Case | Program | Wall (s) | CPU (s) | Peak memory (MiB) |
| --- | --- | --- | --- | --- | --- |
| `small` | famA | r997 | 13.4 (13.3 to 13.5) | 12.9 (12.9 to 13.0) | 1234 (1234 to 1234) |
| `small` | famA | `linkdatagen` | 3.4 (3.3 to 3.4) | 4.3 (4.3 to 4.4) | 1283 (1262 to 1301) |
| `small` | famT | r997 | 13.3 (13.2 to 13.6) | 12.8 (12.6 to 13.0) | 1232 (1232 to 1232) |
| `small` | famT | `linkdatagen` | 3.4 (3.3 to 3.4) | 4.3 (4.3 to 4.3) | 1325 (1325 to 1367) |
| `vcf` | ceu_trio_22_X | r997 | 27.7 (24.7 to 39.9) | 26.8 (23.8 to 39.0) | 1165 (1165 to 1165) |
| `vcf` | ceu_trio_22_X | `linkdatagen` | 39.3 (39.3 to 39.6) | 40.5 (40.4 to 40.8) | 1808 (1807 to 1811) |

| Suite | Case | Wall ratio | CPU ratio | Memory ratio | Output comparison |
| --- | --- | --- | --- | --- | --- |
| `small` | famA | 4.0 | 3.0 | 1.0 | 110 of 138 files identical, 28 exempt |
| `small` | famT | 4.0 | 3.0 | 0.9 | 108 of 138 files identical, 30 exempt |
| `vcf` | ceu_trio_22_X | 0.7 | 0.7 | 0.6 | readers agree; 4 same, 2 same after normalising, 6 known divergence, 21 DIFF |

On the array data of the `small` suite, `linkdatagen` is four times as fast as r997 with the same memory. On the `vcf` suite, `linkdatagen` is slower than r997 and needs more memory. The three VCFs hold a record for every one of the 509,635 markers, and a profile of one run shows that `linkdatagen` spends almost all of its time in the read of these records, one record at a time.

In the `vcf` suite both readers gave the same genotype at 504,731 (NA12891), 507,786 (NA12892) and 507,716 (NA12878) markers, and a different genotype at none. `linkdatagen` called 509,124 markers, kept 506,925 after the Mendel checks and selected 808. The record checksums of the three VCFs were `3ed17f91...` (NA12891), `82f2ae66...` (NA12892) and `dbe6c466...` (NA12878) in both preparations, and the digest of the `linkdatagen` outputs was `e2630a8f...`.

## Adding a suite

A suite is a function in `scripts/benchmark.py` that returns a list of `Case` and is registered in `SUITES`. The functions that run and measure a case and write the report do not depend on the suite. A suite whose inputs take long to make also registers a function in `PREPARE`, which `prepare --suite` runs.
