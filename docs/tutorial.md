# Tutorial: from VCF to a MERLIN LOD table

This tutorial goes from the install of `linkdatagen` to a MERLIN LOD table. It is for readers who know linkage analysis and MERLIN but have not used this tool. You simulate a small family, run `linkdatagen run`, run the MERLIN scripts that it writes, and find the planted linkage peak. Step 7 shows the same steps on a Slurm cluster with real whole-genome data.

An automated test runs the commands on this page. It does not run the blocks that need a download, other software or a cluster.

<details markdown="1">
<summary>How the test treats each block</summary>

A comment above each block says how the test treats it.

- `run` blocks are run as written.
- `install` blocks are run with the local checkout in place of the GitHub URL.
- `skip-network` blocks need the network, GitHub credentials or a downloaded file, so they are not run.
- `skip-external` blocks need software that the test does not install, such as somalier.
- `skip-hpc` blocks are Slurm scripts and commands. The test only checks that the scripts parse.

</details>

## Step 1. Install the tool

Install the tool at a release tag with [uv](https://docs.astral.sh/uv/). If your cluster provides uv as a module, load it first, for example with `module load uv`.

<!-- tutorial: install -->
```sh
uv tool install "git+https://github.com/bahlolab/pylinkdatagen@v0.2.0"
```

Check the install. The command prints `linkdatagen` and its version number.

<!-- tutorial: run -->
```sh
linkdatagen --version
```

If the shell cannot find the command, add the folder that `uv tool dir --bin` prints to your `PATH`.

## Step 2. Build MERLIN

`linkdatagen run` writes input files and scripts for MERLIN, but it does not run MERLIN. The MERLIN licence does not let us redistribute it, so you build it yourself. The scripts need `merlin`, `minx` and `pedwipe` from MERLIN 1.1.2 on your `PATH`.

First, clone the repository. The later steps also use scripts from this clone.

<!-- tutorial: skip-network -->
```sh
git clone --depth 1 --branch v0.2.0 https://github.com/bahlolab/pylinkdatagen.git
```

Then build MERLIN into a folder that you choose, such as `~/merlin`. The script downloads the source from the University of Michigan and checks its SHA-256. It needs network access, `bash`, `curl`, `tar`, `make` and a C++ compiler. The compiler is `c++`, or the one that `CXX` names. On macOS, `xcode-select --install` provides the compiler and `make`.

<!-- tutorial: skip-network -->
```sh
bash pylinkdatagen/scripts/build_merlin.sh ~/merlin
export PATH="$HOME/merlin:$PATH"
```

Add the `export` line to your shell profile, or to your job scripts, so that the programs are found later. Check that they are there. The command prints three paths. If it prints fewer, the missing program is not on your `PATH`.

<!-- tutorial: run -->
```sh
command -v merlin minx pedwipe
```

## Step 3. Required input files

A run needs a pedigree, genotype calls and an annotation.

### Pedigree

The pedigree is a text file in the [PED format](https://gatk.broadinstitute.org/hc/en-us/articles/360035531972-PED-Pedigree-format). It has six whitespace-separated columns and no header. The columns are family ID, individual ID, father's ID, mother's ID, sex, and affection status.

- A founder has `0` for both parents.
- Sex is `1` for male, `2` for female and `0` for unknown. If you want to analyse X, give the sex of everyone, because males have one copy of X.
- Affection status is `1` for unaffected, `2` for affected and `0` for unknown.
- List every family member, including those with no data. Individuals without a VCF sample stay in the pedigree as untyped.

### Genotype calls

The calls are one or more VCF, BCF or gVCF files on the same build as the annotation, GRCh38 or GRCh37. They must include the sites where the whole family matches the reference. Without those records, the run treats the sites as missing. You can get such calls in three ways: per-sample gVCFs, calling at the panel sites, or a joint-called VCF with `--absent-as-ref`. [Linkage from whole-genome sequencing](wgs.md) explains each way, the call filters, and how the run matches VCF sample names to the pedigree.

### Annotation

The annotation is a table of panel sites with allele frequencies and genetic map positions.

## Step 4. Download the annotation

The annotations are assets of the same GitHub release as the tool. Each release from v0.2.0 on holds all of them. The steps below use the GRCh38 annotation, `grch38_1kg30x_decode2019.tsv.gz`. For GRCh37 data, download `grch37_1kg_p3_decode2019.tsv.gz` in the same way. For Global Screening Array FinalReports on GRCh37, download `grch37_gsa_v1-v4_1kg_p3_decode2019.tsv.gz`.

Download the annotation in a browser, then check it.

1. Open `https://github.com/bahlolab/pylinkdatagen/releases/`.
2. Download `grch38_1kg30x_decode2019.tsv.gz` and `grch38_1kg30x_decode2019.tsv.gz.sha256` into the same folder.
3. Compare the file with its `.sha256` file, using the command below for your system. If they match, the command prints `OK`. If they do not match, delete both files before you download them again, because a browser saves a second copy under a new name.

On Linux, use `sha256sum`:

<!-- tutorial: skip-network -->
```sh
sha256sum -c grch38_1kg30x_decode2019.tsv.gz.sha256
```

macOS has no `sha256sum`, so use `shasum -a 256` there:

<!-- tutorial: skip-network -->
```sh
shasum -a 256 -c grch38_1kg30x_decode2019.tsv.gz.sha256
```

You pass the file to `linkdatagen run` with `--annot`. Choose `--pop` from the population names in the annotation's `##populations` header line. The worked example below uses a synthetic annotation with one population, `ALL`.

### Optional: download on a cluster without a browser

Use this route when you work on a machine that has no browser. Pick one of two ways.

**Option A. The GitHub CLI.** If `gh` is installed and you are signed in, one command downloads both files. Then run the checksum command from above.

<!-- tutorial: skip-network -->
```sh
gh release download v0.2.0 --repo bahlolab/pylinkdatagen --pattern 'grch38_1kg30x_decode2019.tsv.gz*'
```

**Option B. `curl`.** Follow these steps.

a. Make a personal access token on GitHub with read access to the repository. Put it in `GITHUB_TOKEN`. Keep it out of shared files.

<!-- tutorial: skip-network -->
```sh
export GITHUB_TOKEN=...
```

b. List the release's assets. In the output, find the `id` next to the `name` of the annotation and of its `.sha256` file.

<!-- tutorial: skip-network -->
```sh
curl -sSL -H "Authorization: Bearer $GITHUB_TOKEN" \
  https://api.github.com/repos/bahlolab/pylinkdatagen/releases/tags/v0.2.0
```

c. Download the annotation by its asset ID. The `Accept: application/octet-stream` header makes the API return the file and not its description.

<!-- tutorial: skip-network -->
```sh
curl -sSL -H "Authorization: Bearer $GITHUB_TOKEN" \
  -H "Accept: application/octet-stream" \
  -o grch38_1kg30x_decode2019.tsv.gz \
  https://api.github.com/repos/bahlolab/pylinkdatagen/releases/assets/ANNOTATION_ASSET_ID
```

d. Download the `.sha256` file in the same way, with its own asset ID.

<!-- tutorial: skip-network -->
```sh
curl -sSL -H "Authorization: Bearer $GITHUB_TOKEN" \
  -H "Accept: application/octet-stream" \
  -o grch38_1kg30x_decode2019.tsv.gz.sha256 \
  https://api.github.com/repos/bahlolab/pylinkdatagen/releases/assets/SHA256_ASSET_ID
```

e. Check the SHA-256 with `sha256sum -c` or `shasum -a 256 -c`, as above.

## Step 5. Check sex and relatedness

A wrong sex or a swapped sample gives wrong linkage results, so check both before the run with a tool that uses the whole genome. For example, [somalier](https://github.com/brentp/somalier) compares the pedigree with the genotypes of all samples:

<!-- tutorial: skip-external -->
```sh
somalier extract -d extracted/ -s sites.GRCh38.vcf.gz -f GRCh38.fa sample.vcf.gz
somalier relate --ped family.ped -o somalier/family extracted/*.somalier
```

In `somalier/family.samples.tsv`, look at the predicted sex of each sample. In `somalier/family.pairs.tsv`, compare the relatedness of each pair with the pedigree. Correct the pedigree or remove the sample before you continue.

`linkdatagen run` also checks sex and relatedness. By default it only warns, and it still writes the MERLIN files. Read every warning. To stop the run when it finds a problem, use `--sex-check fail` and `--relatedness-check fail`.

## Step 6. Worked example on a simulated family

The script `scripts/simulate_family.py` simulates a three-generation family of 14 people on chromosomes 1, 2 and X. Twelve of them have calls. It writes a VCF, a synthetic annotation with a map of 1 cM per Mb, and one pedigree for each of two planted traits. One trait is dominant and fully penetrant, at 31 cM on chromosome 1. The other is X-linked recessive. The data are not real, and a fixed seed gives the same family each time.

The script is in the clone from Step 2. `uv run` installs the packages that it needs.

<!-- tutorial: run -->
```sh
uv run pylinkdatagen/scripts/simulate_family.py example
```

It prints where each trait was planted and the cM interval where its LOD is highest:

```text
dominant: planted on chromosome 1 at 31.0 cM; the LOD is highest from 23.3 to 32.8 cM
x_recessive: planted on chromosome X at 33.0 cM; the LOD is highest from 30.2 to 34.8 cM
```

This tutorial follows the dominant trait. Move into the folder and look at the pedigree. Individuals 1 and 2 are the founders of the first generation. They are in the pedigree but have no VCF sample.

<!-- tutorial: run -->
```sh
cd example
cat dominant.ped
```

### Run `linkdatagen run`

<!-- tutorial: run -->
```sh
linkdatagen run \
  --ped dominant.ped \
  --vcf family.vcf \
  --annot annot.tsv.gz \
  --pop ALL \
  --out run
```

The run takes a few seconds. It prints two warnings that name the untyped individuals 1 and 2, a warning that the relatedness check did not run, and a last line.

The last line is:

```text
1800 sites called, 1800 after Mendel checks, 600 selected. Outputs in run
```

The first two warnings are expected, because individuals 1 and 2 have no data. The third says that the relatedness check did not run. That check needs markers over at least 1,750 cM of the autosomes, and this family has 130 cM.

The last line gives three counts: the markers called, the markers left after the Mendel checks, and the markers selected. The run selects one marker per 0.3 cM bin. The sites are 0.1 cM apart, so it selects every third site.

### Read the QC outputs

Everything is in `run/`. [Outputs of `linkdatagen run`](outputs.md) details every file and field. That page gives an order for reading them, which starts with the messages on the terminal and then `run.json`. Here, look at `run.json` and the QC tables below.

<!-- tutorial: run -->
```sh
head -12 run/run.json
column -t run/chrX_HetRatioPerSample.txt
cat run/MendelErrorsPerSample.txt
head -4 run/SNP_SelectedCountPerChromosome.txt
```

- In `run.json`, `markers` gives the counts at each step, `vcf.ref_mismatch` must be 0, and `sample_matching.unmatched_individuals` lists individuals with no VCF sample. A `unknown_build_files` entry means that the VCF's contig lengths could not tell the build, so check the build yourself. The toy VCF is listed because its contig lengths match no known build.
- In `chrX_HetRatioPerSample.txt`, the last column must be `ok` for every genotyped individual. Males have an X heterozygosity ratio near 0 and females near 1. Anything else means a wrong sex code or a mixed sample.
- In `MendelErrorsPerSample.txt`, one individual with many more errors than the others points to a sample swap or bad calls, and not to bad luck.
- In `SNP_SelectedCountPerChromosome.txt`, every chromosome that you expect must have markers, and the mean heterozygosity is near 0.5 for a common-variant panel. The toy family has chromosomes 1, 2 and X, so the other chromosomes show 0 markers.

For a real run, read the other tables as well. The [troubleshooting page](troubleshooting.md) says what to do when a check looks wrong, and the [sections on checking a run](wgs.md#checking-a-run) in the WGS guide explain the relatedness, population-fit and absolute sex checks.

### The MERLIN scripts and the disease model

`run/merlin/` has a set of files for each chromosome (`.ped`, `.dat`, `.map`, `.freq`, and an `.in` script), and `run/merlin/genome/` has the whole-genome files. Chromosome X is `23`. Each `.in` script runs MERLIN's error check, removes the unlikely genotypes it finds with `pedwipe`, and then runs the analysis. The scripts need a `param.tbl` file with the disease model in the folder where they run. The generated `README.txt` gives example models.

!!! warning "The model here is an example only"
    This tutorial uses the README's `Rare_dominant` line so that the example runs. It matches the model that the test suite plants in the simulated family. It is not advice. You choose the disease model for a real analysis: the allele frequency, the penetrances, and which models to try. This tool does not recommend one.

<!-- tutorial: run -->
```sh
cd run/merlin
grep 'Rare_dominant$' README.txt > param.tbl
cat param.tbl
```

The file has one line: the trait name `Disease`, the disease allele frequency 0.001, the penetrances for 0, 1 and 2 copies of the allele, and the model label. Now run the scripts for chromosomes 1, 2 and X. Run each once per folder. Each script replaces its `.ped` and `.dat` files with the wiped versions, and all of them share `param.tbl` and the names `wiped.*`, so run them one after the other, not at the same time in one folder.

<!-- tutorial: run -->
```sh
for chrom in 1 2 23; do
  bash -e merlin_${chrom}_dominant.in > /dev/null
done
ls *-parametric.tbl
```

MERLIN writes the unlikely genotypes it flagged to `merlin_<chr>_dominant.err`, and the analysis reads the genotypes with those set to missing. The scripts also write a PDF of the LOD curves for each chromosome.

### Read the LOD table

The parametric LOD table for each chromosome is `merlin_<chr>_dominant-parametric.tbl`. Its columns are `CHR`, `POS`, `LABEL`, `MODEL`, `LOD`, `ALPHA` and `HLOD`. `POS` is in Morgans, so multiply it by 100 for cM. Print the highest LOD of each chromosome and where it is:

<!-- tutorial: run -->
```sh
for chrom in 1 2 23; do
  table=merlin_${chrom}_dominant-parametric.tbl
  awk -F'\t' -v name="$table" '
    NR > 1 && $5 != "na" && $5 !~ /INF/ && (best == "" || $5 + 0 > best) {
      best = $5 + 0; cm = $2 * 100
    }
    END { print name, best, cm }' "$table"
done
```

The output has one line per chromosome, in the order 1, 2 and X, as the table name, the highest LOD and its position in cM:

```text
merlin_1_dominant-parametric.tbl 2.4081 28.1
merlin_2_dominant-parametric.tbl -4.487 61
merlin_23_dominant-parametric.tbl -2.2077 37.2
```

Chromosome 1 has a maximum LOD of 2.41 at 28.1 cM. This is inside the interval from 23.3 to 32.8 cM where the simulation predicts the highest LOD. The curve is flat there, because this small family has too few meioses to separate the positions. Chromosomes 2 and X have no positive LOD.

In real data, a peak is a place to look closer, not a result. Ask these questions:

- How many families and meioses support the peak?
- Do all family members have calls at the markers in the region?
- Does another model fit as well?

The scripts in `genome/` write `-parametric.tbl` files that you read in the same way. If all LODs are near 0, or MERLIN reports many unlikely genotypes, read [Troubleshooting](troubleshooting.md).

### Plot the LOD across the genome

To see all chromosomes at once, run the plotting script from the folder with the MERLIN outputs, here `run/merlin`. The script is in the `examples` folder of the clone from Step 2. It merges the `merlin_<chr>_dominant-parametric.tbl` tables and draws one genome-wide LOD plot. The script finds the file stem (here `dominant`) on its own when the folder has only one, and otherwise `--stem` names it. The `--label` option picks one MODEL label when a table has several, and `--nonparametric Pairs` overlays the Kong and Cox LOD of the `Pairs` analysis when the nonparametric tables exist:

<!-- tutorial: run -->
```sh
uv run ../../../pylinkdatagen/examples/plot_lod.py --out dominant
```

It writes `dominant.html`, `dominant.png`, `dominant.svg` and a merged table `dominant.tsv` with the chromosome, position in cM, cumulative position and LOD. The repository does not include a plot image, because it depends on your data.

## Step 7. Run on a Slurm cluster (optional)

A genome-wide whole-genome run is often too large to run locally. Run `linkdatagen run` and the MERLIN scripts as batch jobs.

We measured genome-wide runs on a node with 4 CPUs. A trio from a joint VCF needs about 64 GB of memory and takes up to 3 hours. A trio of gVCFs, cut down to the annotation's sites first, used 46 GB and took 65 minutes (see [Linkage from whole-genome sequencing](wgs.md)). Memory depends mostly on the number of sites in the annotation, so a small VCF still needs more than 32 GB.

This script runs `linkdatagen run`. Replace the paths, the population and the module line with your own. If your cluster provides uv as a module, load it. If the MERLIN build is not on the default `PATH` of batch jobs, add it as well.

<!-- tutorial: skip-hpc -->
```bash
#!/bin/bash
#SBATCH --job-name=linkdatagen
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=linkdatagen_%j.log

module load uv   # only if your cluster provides uv as a module; remove it otherwise
set -euo pipefail

export PATH="$HOME/.local/bin:$PATH"   # where `uv tool install` puts linkdatagen

linkdatagen run \
  --ped /path/to/family.ped \
  --vcf /path/to/family.vcf.gz \
  --annot /path/to/grch38_1kg30x_decode2019.tsv.gz \
  --pop EUR \
  --out /path/to/run
```

The MERLIN scripts use much less than the run itself for a small family, but their time and memory grow steeply with the size of the pedigree. The [troubleshooting page](troubleshooting.md#merlin-runs-out-of-memory-or-is-too-slow-on-a-large-pedigree) explains how to work out whether a family is too big.

The scripts need `param.tbl`, which holds your disease model. Write it beforehand, in a folder of your own, because the run's `merlin/` folder does not exist until the first job has finished. The job copies it in and runs the chromosomes one after the other.

For the MERLIN job, start with 8 GB and 4 hours, then adjust for your pedigree. We did not measure these two values.

<!-- tutorial: skip-hpc -->
```bash
#!/bin/bash
#SBATCH --job-name=merlin
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=merlin_%j.log
set -euo pipefail

export PATH="$HOME/merlin:$PATH"   # where scripts/build_merlin.sh put MERLIN

cd /path/to/run/merlin
cp /path/to/your/param.tbl .
for chrom in $(seq 1 23); do
  bash -e "merlin_${chrom}_STEM.in" > /dev/null
done
```

Replace `STEM` with the pedigree file name without its last extension, as in `family` for `family.ped`. A chromosome with no selected markers has no script, so remove it from the loop. Submit the jobs, make the second wait for the first, and check them afterwards:

<!-- tutorial: skip-hpc -->
```sh
first=$(sbatch --parsable linkdatagen.sbatch)
sbatch --dependency=afterok:$first merlin.sbatch
squeue -u "$USER"
sacct -j "$first" --format=JobID,Elapsed,MaxRSS,State
```

Do not run either step on a login node. The first job's last line tells you how many markers were selected, and the log holds every warning. Read the log before you look at any LOD.

## What to do next

- Run the checks that this page leaves to you on your own data, and read each warning in the log and in the QC tables.
- Choose and justify your own disease models. [Running the MERLIN scripts under your own model](models.md) shows the file formats and commands for models, liability classes, affected-only coding, non-parametric runs and simulation, with placeholder values.
- For whole-genome calls, read [Linkage from whole-genome sequencing](wgs.md).
- For every output file and `run.json` field, read [Outputs of `linkdatagen run`](outputs.md).
- When a check fails, read [Troubleshooting](troubleshooting.md).
