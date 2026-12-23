# Benchmarks against r997

`scripts/benchmark.py` measures `linkdatagen` against the Perl r997 on the same inputs, on the same machine, one after the other. You can run it on your own hardware, so you can check any timing for yourself.

## What you need

- A checkout of the repository and [uv](https://docs.astral.sh/uv/).
- podman or apptainer. r997 runs inside the oracle container. `scripts/oracle.py` builds the image with podman, and the benchmark runs it with apptainer when `PYLINKDATAGEN_ORACLE_SIF` is set, else with podman (see [Apptainer](#apptainer)).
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
| `--suite` | The suite to run: `small`, `vcf` or `genome`. |
| `--out` | The folder for the runs and the results. |
| `--repeat` | How many times each program runs on each family, at least 1 (default 3). |
| `--memory` | A memory limit for the container, such as `8g` (default: none). podman only. |
| `--r997-limit` | Stop an r997 run after this many seconds (default: no limit). See [Time limit](#time-limit). |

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
2. It downloads the hs37d5 reference (about 0.9 GB) from the 1000 Genomes server into `$PYLINKDATAGEN_CACHE/benchmark/ref`, which the `vcf` and `genome` suites share, and checks the size and the SHA-256 of the FASTA, its index and its gzip index. The values are in `scripts/benchmark.py`; the server does not publish them.
3. It writes the annotations of r997, the call targets, and the copy of the release annotation cut to chromosomes 22 and X (the markers of the annotation on those chromosomes).
4. For each of the three people it takes chromosomes 22 and X of the public high-coverage BAM file from the 1000 Genomes copy on Amazon S3, one window of 5 Mb at a time, four windows at a time (`--jobs N` sets another number). It checks the contig names and lengths against the reference. For each window that holds a target site, it reads every read that overlaps the window (five tries), calls the window's target sites with `bcftools mpileup -I` and `bcftools call -m -a GQ`, as `scripts/annotation/hg19_trio_calls.sbatch` does, and deletes the window's BAM. A window without a target site is not read. Each site is called in the one window that holds it, from all the reads that overlap it.
5. It joins the window calls with `bcftools concat` and writes one VCF with `chr` contigs for each person. A window whose call is finished stays on disk, so a run that stopped goes on where it was.

The BAM files of a person are never on the disk as a whole: the disk holds at most four window BAMs (or `--jobs`). One window (chromosome 22, 20,000,000 to 24,999,999, NA12891) was 371 MB (370,641,063 bytes, 1,075,558 reads) and took 41 seconds to read on one connection, so four windows hold about 1.5 GB. The download size is the same as for whole BAM files. Windows of another place have another size.

The preparation writes `request.json` in its folder, with the test regions and the SHA-256 of the release annotation. A later preparation in a folder that holds files of another request, or files with no `request.json`, stops with a message and deletes nothing: delete the folder or use another cache folder. A preparation that stops leaves no `prepared.json`, so the suite does not run on half-made inputs.

To test the preparation and the suite on a few megabytes of reads, add `--test-region CONTIG:START-END` (repeatable, on a contig of the suite) and use a cache folder of its own, so that the small input never sits where the full suite looks for it:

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

A `vcf` folder made before the reference moved to `benchmark/ref` holds it in `benchmark/vcf/ref`. The preparation uses that copy when `benchmark/ref` has none. To share it with the `genome` suite, move it once: `mv $PYLINKDATAGEN_CACHE/benchmark/vcf/ref $PYLINKDATAGEN_CACHE/benchmark/ref`.

## The genome suite

The `genome` suite is the `vcf` suite on chromosomes 1 to 22 and X: the same trio, the same steps and the same comparison. Its inputs go to `$PYLINKDATAGEN_CACHE/benchmark/genome`:

```sh
uv run scripts/benchmark.py prepare --suite genome --jobs 16
uv run scripts/benchmark.py run --suite genome --r997-limit 14400 --out bench-genome
```

The GRCh37 release annotation holds only chromosomes 1 to 22 and X, so `linkdatagen` reads a copy of it with every row, and r997 reads the annotation that `scripts/oracle_vcf.py annot` makes from the same rows. `linkdatagen` drops the rows in the pseudoautosomal regions of X (entry 17), and so does the r997 annotation. A test region can be on any of the 23 chromosomes, and a test-mode preparation covers only the chromosomes of its test regions. With the test regions `1:20000000-20050000`, `22:20000000-20050000` and `X:20000000-20050000`, the VCFs hold 476 markers for each person and `linkdatagen` selects one marker on each chromosome. The MERLIN maps then differ from r997 by the small number that r997 adds to the position of a marker alone on its chromosome (entry 5).

The preparation reads all of the three BAM files, window by window, so it needs a fast and stable network connection. Use `scripts/annotation/benchmark_genome.sbatch` to run the two commands as a Slurm job. The script only sets the variables of its header and calls `prepare` and `run`.

## Time limit

`run --r997-limit SECONDS` stops an r997 run that is still running after that many seconds. The run goes under GNU `timeout` inside the container, which sends TERM at the limit and KILL 10 seconds later. In the `vcf` and `genome` suites the limit holds for the two Perl steps together. A stopped run stays in the report, with its time and peak memory at the stop, and the report says that r997 did not finish. The ratios are then lower bounds ("at least"). r997 runs no more repeats after a stop, `linkdatagen` runs all of its repeats, and the report gives no output comparison. A stop does not make the run a failure. The limit also holds for the untimed r997-tiebreak run of the output comparison. If only that run is stopped, the case has no output comparison, the report says "NOT COMPARED" for it, and the command exits with 1.

An r997 run that fails for another reason is a failure of the case. r997 then runs no more repeats, `linkdatagen` runs all of its repeats, and the report keeps the times with no output comparison. The same holds for a `vcf` or `genome` case whose untimed r997-tiebreak run fails.

## Apptainer

When `PYLINKDATAGEN_ORACLE_SIF` is set, the benchmark runs r997 with apptainer, from the file that the variable names, even if podman is on the `PATH`. To make the file, build the oracle image with podman on a machine of the same CPU type, write it to an archive with `podman save -o oracle.tar pylinkdatagen-oracle`, and convert the archive with `apptainer build oracle.sif docker-archive://oracle.tar`.

Apptainer runs the container as a normal child process, without a virtual machine. So the benchmark measures each r997 step from outside the container, as it measures `linkdatagen`, and the r997 numbers include the start of the container. The report says so. The container record gives the version of apptainer, the path and SHA-256 of the sif file and the CPU architecture that `uname -m` gives inside the container. The run stops if that architecture is not the one of the host. `--memory` needs podman.

## What is measured

For every run the report gives the wall time, the CPU time (user plus system) and the peak resident memory. For each family it gives the median and the range over the repeats, and the ratio of the medians, r997 over `linkdatagen`.

- `linkdatagen` runs as a child process. The numbers come from the operating system's account of that process, so they are measured in the same way on Linux and on macOS. They include the start of Python and the import of the packages.
- With podman, r997 runs under GNU `time -v` inside the container, so the start of the container is not in its numbers. With apptainer, r997 is measured from outside the container, so its numbers include the start of the container. The report also gives the time that an empty container takes to start, measured on its own, so that you can see what the container adds. On macOS and Windows, podman runs the container in a virtual machine, so r997 can run slower there than on Linux.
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

These are the results of two machines, as examples of a report: a laptop for the `small` and `vcf` suites and a cluster node for the `genome` suite. Run the suites on your machine for numbers that apply to it.

- Host: Apple M4, 10 cores, 24 GiB memory, macOS (Darwin 25.6.0, arm64), APFS.
- Container: podman 5.6.2, the oracle image built for arm64, no memory limit. An empty container started in 0.2 to 0.5 s.
- Software: Python 3.12.11, polars 2.2.0, numpy 2.5.5, cyvcf2 0.35.1, `linkdatagen` 0.3.0 at commits `e79f2dc` (`vcf`) and `eff595c` (`small`), 22 and 23 December 2026.

Each cell is the median of three repeats, with the range in brackets. The ratio is r997 over `linkdatagen`, so a ratio above 1 means that `linkdatagen` needed less.

| Suite | Case | Program | Wall (s) | CPU (s) | Peak memory (MiB) |
| --- | --- | --- | --- | --- | --- |
| `small` | famA | r997 | 13.4 (13.3 to 13.5) | 12.9 (12.9 to 13.0) | 1234 (1234 to 1234) |
| `small` | famA | `linkdatagen` | 3.4 (3.3 to 3.4) | 4.3 (4.3 to 4.4) | 1283 (1262 to 1301) |
| `small` | famT | r997 | 13.3 (13.2 to 13.6) | 12.8 (12.6 to 13.0) | 1232 (1232 to 1232) |
| `small` | famT | `linkdatagen` | 3.4 (3.3 to 3.4) | 4.3 (4.3 to 4.3) | 1325 (1325 to 1367) |
| `vcf` | ceu_trio_22_X | r997 | 25.3 (25.3 to 39.7) | 24.5 (24.4 to 38.7) | 1165 (1165 to 1165) |
| `vcf` | ceu_trio_22_X | `linkdatagen` | 12.6 (12.5 to 12.9) | 13.6 (13.6 to 13.7) | 1817 (1814 to 1824) |

| Suite | Case | Wall ratio | CPU ratio | Memory ratio | Output comparison |
| --- | --- | --- | --- | --- | --- |
| `small` | famA | 4.0 | 3.0 | 1.0 | 110 of 138 files identical, 28 exempt |
| `small` | famT | 4.0 | 3.0 | 0.9 | 108 of 138 files identical, 30 exempt |
| `vcf` | ceu_trio_22_X | 2.0 | 1.8 | 0.6 | readers agree; 4 same, 2 same after normalising, 6 known divergence, 21 DIFF |

On the array data of the `small` suite, `linkdatagen` is four times as fast as r997 with the same memory. On the `vcf` suite, where the three VCFs hold a record for every one of the 509,635 markers, `linkdatagen` is twice as fast as r997 and needs 1.6 times the memory.

In the `vcf` suite both readers gave the same genotype at 504,731 (NA12891), 507,786 (NA12892) and 507,716 (NA12878) markers, and a different genotype at none. `linkdatagen` called 509,124 markers, kept 506,925 after the Mendel checks and selected 808. The record checksums of the three VCFs were `3ed17f91...` (NA12891), `82f2ae66...` (NA12892) and `dbe6c466...` (NA12878) in both preparations, and the digest of the `linkdatagen` outputs was `e2630a8f...`.

### The genome suite on a cluster

The `genome` suite ran as a Slurm job with `scripts/annotation/benchmark_genome.sbatch`.

- Host: Intel Xeon E5-2690 v4 (2.60 GHz), a job with 16 CPUs and 128 GB of memory, Linux (x86_64), NFS.
- Container: apptainer 1.4.1, the oracle image built for amd64, no memory limit. An empty container started in 0.14 s. r997 is measured from outside the container.
- Software: Python 3.12.11, polars 2.2.0, numpy 2.5.5, cyvcf2 0.35.1, `linkdatagen` 0.3.0 at commit `3e359a5`, 23 December 2026.

| Suite | Case | Program | Wall (s) | CPU (s) | Peak memory (MiB) |
| --- | --- | --- | --- | --- | --- |
| `genome` | ceu_trio_genome | r997 | 1211.8 (1154.4 to 1302.8) | 1200.5 (1145.5 to 1289.5) | 22569 (22568 to 22570) |
| `genome` | ceu_trio_genome | `linkdatagen` | 1034.7 (1017.8 to 1048.4) | 1118.6 (1109.0 to 1136.2) | 29031 (29030 to 29045) |

| Suite | Case | Wall ratio | CPU ratio | Memory ratio | Output comparison |
| --- | --- | --- | --- | --- | --- |
| `genome` | ceu_trio_genome | 1.2 | 1.1 | 0.8 | readers agree; 32 same, 26 same after normalising, 27 known divergence, 53 DIFF |

On the whole genome the three VCFs hold a record for every one of the 10,675,416 markers. `linkdatagen` took 17 minutes and r997 took 20 minutes, so `linkdatagen` is 1.2 times as fast, and it needs 1.3 times the memory. The preparation of the inputs took 1 hour 48 minutes with 16 windows at a time.

Both readers gave the same genotype at 10,645,907 (NA12891), 10,646,931 (NA12892) and 10,644,978 (NA12878) markers, and a different genotype at none. `linkdatagen` called 10,667,126 markers, kept 10,636,067 after the Mendel checks and selected 11,855. The record checksums of the three VCFs were `a718d7ad...` (NA12891), `e6ee85cd...` (NA12892) and `b7048421...` (NA12878), and the digest of the `linkdatagen` outputs was `8028c62d...`.

## Adding a suite

A suite is a function in `scripts/benchmark.py` that returns a list of `Case` and is registered in `SUITES`. The functions that run and measure a case and write the report do not depend on the suite. A suite whose inputs take long to make also registers a function in `PREPARE`, which `prepare --suite` runs.
