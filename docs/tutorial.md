# Tutorial: from VCF to a MERLIN LOD table

This tutorial takes you from installing `linkdatagen` to a MERLIN LOD table. It is written for someone who knows linkage analysis and MERLIN but has not used this tool. You will install the tool, simulate a small family, run `linkdatagen run`, run the MERLIN scripts that it writes, and find the planted linkage peak. The later sections show how the same steps run on a Slurm cluster with real whole-genome data.

The commands on this page are tested. A test runs the shell blocks that are marked as runnable, so they do not drift from the code. Blocks that need GitHub credentials, a download or a cluster are not run.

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

The repository is private. You need collaborator access to `bahlolab/pylinkdatagen`, and GitHub must know who you are. The simplest way is an SSH key that is added to your GitHub account. Install the tool at a release tag with [uv](https://docs.astral.sh/uv/). If your cluster provides uv as a module, load it first, for example with `module load uv`.

<!-- tutorial: install -->
```sh
uv tool install "git+ssh://git@github.com/bahlolab/pylinkdatagen@v0.2.0"
```

A plain `https://` address fails for a private repository, because uv does not show a password prompt. If you have no SSH key, sign in with `gh auth login` and run `gh auth setup-git`. This lets git use your GitHub login. Then use the same command with `git+https://github.com/bahlolab/pylinkdatagen@v0.2.0`.

Check the install. The command prints `linkdatagen` and its version number.

<!-- tutorial: run -->
```sh
linkdatagen --version
```

If the shell cannot find the command, add the folder that `uv tool dir --bin` prints to your `PATH`.

## Step 2. Build MERLIN

`linkdatagen run` writes input files and scripts for MERLIN, but does not run MERLIN. The MERLIN licence does not allow us to redistribute it, so you build it yourself. The scripts need `merlin`, `minx` and `pedwipe` from MERLIN 1.1.2 on your `PATH`.

First clone the repository at the tag. The clone also gives you the example scripts used below. This command needs the same SSH key as Step 1.

<!-- tutorial: skip-network -->
```sh
git clone --depth 1 --branch v0.2.0 git@github.com:bahlolab/pylinkdatagen.git
```

If you have no SSH key, the clone fails with `Permission denied (publickey)`. In that case, sign in with `gh auth login`. Then run `gh config set git_protocol https` first. After that, run `gh repo clone bahlolab/pylinkdatagen -- --depth 1 --branch v0.2.0`. You can also clone the `https://` address with a git credential helper.

Then build MERLIN into a folder that you choose, such as `~/merlin`. The script downloads the source from the University of Michigan and checks its SHA-256. It needs `bash`, `curl`, `tar`, `make`, a C++ compiler (`c++`, or the one named in `CXX`) and network access. On macOS, `xcode-select --install` provides the compiler and `make`.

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

## Step 3. Know the files you bring

A run needs a pedigree, genotype calls and an annotation.

**The pedigree** is a text file with six whitespace-separated columns and no header. The columns are family ID, individual ID, father's ID, mother's ID, sex, and affection status.

- A founder has `0` for both parents.
- Sex is `1` for male, `2` for female and `0` for unknown. Fill in the sex of everyone if you want to analyse X, because males are treated as hemizygous there.
- Affection status is `1` for unaffected, `2` for affected and `0` for unknown.
- List every family member, also those with no data. Those without a VCF sample stay in the pedigree as untyped individuals.

**The genotype calls** are one or more VCF, BCF or gVCF files on GRCh38 or GRCh37, the same build as the annotation. The calls must include sites where the family matches the reference, not only variant sites. Otherwise a missing record is read as a missing call. There are three routes to such calls: per-sample gVCFs, calling at the panel sites, or a joint-called VCF with `--absent-as-ref`. [Linkage from whole-genome sequencing](wgs.md) explains each route, how VCF sample names are matched to pedigree individuals, and the call filters.

**The annotation** is a version-2 table of panel sites with allele frequencies and genetic map positions. The next step downloads it.

## Step 4. Download the annotation

The annotations are assets of the same GitHub release as the tool. Each release from v0.2.0 on holds all of them. They are private, like the repository. The steps below use the GRCh38 annotation, `grch38_1kg30x_decode2019.tsv.gz`. For GRCh37 data, download `grch37_1kg_p3_decode2019.tsv.gz` in the same way. For Global Screening Array FinalReports on GRCh37, download `grch37_gsa_v1-v4_1kg_p3_decode2019.tsv.gz`. This step is for real data. The worked example in Step 6 uses a synthetic annotation, so you can skip to Step 6 now and come back later.

Download the annotation in a browser, then check it.

1. Sign in to GitHub. Then open `https://github.com/bahlolab/pylinkdatagen/releases/tag/v0.2.0`. A private repository shows a 404 page if you are not signed in.
2. Download `grch38_1kg30x_decode2019.tsv.gz` and `grch38_1kg30x_decode2019.tsv.gz.sha256`. Save both in the same folder.
3. Check the file against its `.sha256` file. The check prints `OK` when the two match. If the check fails, delete both files and download them again. A browser saves a second copy under a new name, and the check would read the old copy.

On macOS, Safari may unpack the `.gz` file after the download. If the check cannot find the `.gz` file, turn off "Open safe files after downloading" in Safari or use another browser. Then download the file again.

Do the next check in the folder that holds both files. Move the files there, or use `cd` to go to your download folder. If the run happens on a cluster, copy the annotation to the cluster first, for example with `scp`, and check it again there.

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

This step is for real data. The simulated family in Step 6 needs no check, so you can skip to Step 6 now.

`linkdatagen run` checks sex and relatedness itself, but the checks only warn by default (`--sex-check warn`, `--relatedness-check warn`).

The run goes on, and writes the MERLIN files, whatever the checks find.

A wrong sex or a swapped sample gives wrong linkage results, so check both before the run. Use a tool that works on the whole genome. Then read every warning that the run prints and every QC table it writes. For example, [somalier](https://github.com/brentp/somalier) compares the pedigree with the genotypes of all samples:

<!-- tutorial: skip-external -->
```sh
somalier extract -d extracted/ -s sites.GRCh38.vcf.gz -f GRCh38.fa sample.vcf.gz
somalier relate --ped family.ped -o somalier/family extracted/*.somalier
```

Look at the sex predicted for each sample and at each pair's relatedness compared with the pedigree in `somalier/family.samples.tsv` and `somalier/family.pairs.tsv`. Fix the pedigree, or remove the sample, before you go on. Use `--sex-check fail` and `--relatedness-check fail` once you trust your inputs, so that a new problem stops the run.

## Step 6. Run a worked example on a simulated family

The repository has a script that simulates a three-generation family of 14 people, 12 of them with calls, over chromosomes 1, 2 and X, using a fixed seed. It writes a VCF, a synthetic annotation on a 1 cM per Mb map, and a pedigree for each of two planted traits.

A fully penetrant dominant trait is planted on chromosome 1 at 31 cM, and an X-linked recessive trait on X. Nothing in the data is real.

The script is `scripts/simulate_family.py` in the clone from Step 2, and it is a uv script, so `uv run` fetches what it needs.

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

Each of linkdatagen's own warnings is a single line that starts with `Warning:`, with no file path or source line after it. Warnings from other packages keep their usual format. The last line is:

```text
1800 sites called, 1800 after Mendel checks, 600 selected. Outputs in run
```

Read the warnings. The first two are expected, because the first-generation founders have no data.

The relatedness check needs the called markers to cover at least 1,750 cM of the autosomes, and this toy family has 130 cM, so the check did not run. That is why you check relatedness before the run, as above.

The last line gives the markers called, the markers left after the Mendel checks and the markers selected by thinning to one per 0.3 cM bin. Here that is every third site, because the sites are 0.1 cM apart.

### Read the QC outputs

Everything is in `run/`. [Outputs of `linkdatagen run`](outputs.md) names every file and field. That page gives an order for reading them, which starts with the messages on the terminal and then `run.json`. Here, look at `run.json` and the QC tables below.

<!-- tutorial: run -->
```sh
head -12 run/run.json
column -t run/chrX_HetRatioPerSample.txt
cat run/MendelErrorsPerSample.txt
head -4 run/SNP_SelectedCountPerChromosome.txt
```

- In `run.json`, `markers` gives the counts at each step, `vcf.ref_mismatch` should be 0, and `sample_matching.unmatched_individuals` lists individuals with no VCF sample. A `unknown_build_files` entry means that the VCF's contig lengths could not tell the build, so check the build yourself. The toy VCF is listed because its contig lengths match no known build.
- In `chrX_HetRatioPerSample.txt`, the last column should be `ok` for every genotyped individual. Males have an X heterozygosity ratio near 0 and females near 1. Anything else means a wrong sex code or a mixed sample.
- In `MendelErrorsPerSample.txt`, one individual with many more errors than the others points to a sample swap or bad calls, and not to bad luck.
- In `SNP_SelectedCountPerChromosome.txt`, every chromosome that you expect should have markers, and the mean heterozygosity should be near 0.5 for a common-variant panel. The toy family has chromosomes 1, 2 and X, so the other chromosomes show 0 markers.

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

Chromosome 1 peaks at a LOD of 2.41, at 28.1 cM. The trait was planted at 31 cM and the LOD is highest from 23.3 to 32.8 cM, so the peak lies inside the planted segment. Chromosomes 2 and X have no positive LOD. The curve is flat at the top, within the planted segment, because there the trait segregates exactly with the disease haplotype and this small family has few meioses to tell positions apart. The `-parametric.tbl` files from the genome scripts in `genome/` are read in the same way. For real data, a peak is a place to look closer, not a result. Look at how many families and meioses support it, whether the markers in the region are called in the whole family, and whether another model fits as well. [Troubleshooting](troubleshooting.md) covers what to do if all LODs are near 0 or MERLIN reports many unlikely genotypes.

### Plot the LOD across the genome

To see all chromosomes at once, run the plotting script from the folder with the MERLIN outputs, here `run/merlin`. The script is in the `examples` folder of the clone from Step 2. It merges the `merlin_<chr>_dominant-parametric.tbl` tables and draws one genome-wide LOD plot. The script finds the file stem (here `dominant`) on its own when the folder has only one, and otherwise `--stem` names it. The `--label` option picks one MODEL label when a table has several, and `--nonparametric Pairs` overlays the Kong and Cox LOD of the `Pairs` analysis when the nonparametric tables exist:

<!-- tutorial: run -->
```sh
uv run ../../../pylinkdatagen/examples/plot_lod.py --out dominant
```

It writes `dominant.html`, `dominant.png`, `dominant.svg` and a merged table `dominant.tsv` with the chromosome, position in cM, cumulative position and LOD. The repository does not include a plot image, because it depends on your data.

## Step 7. Run on a Slurm cluster (optional)

A genome-wide whole-genome run is too big for a login node. Run `linkdatagen run` and the MERLIN scripts as batch jobs.

These figures were measured on genome-wide runs on a node with 4 CPUs. A trio from a joint VCF needs about 64 GB of memory and finishes within about 3 hours. The peak memory depends mostly on the number of sites in the annotation, and it grows further with the size of the VCF. A small VCF still needs more than 32 GB with a release annotation, as [PLINK data](plink.md) reports for chip data.

A trio of gVCFs peaked at about 46 GB and took about 65 minutes after the gVCFs were cut down to the annotation's sites, as the gVCF section of [Linkage from whole-genome sequencing](wgs.md) explains. Ask for 64 GB and 8 hours the first time. After the run, lower the time request to what the run used. Keep the memory request at 64 GB with a release annotation, because the peak is short and the `MaxRSS` that `sacct` reports can miss it.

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

A first request of 8 GB and 4 hours is a guess to adjust for your pedigree after a first run. These figures were not measured.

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
