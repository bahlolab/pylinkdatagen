# Testing against the Perl

The port is checked against the Perl LINKDATAGEN it replaces. A container (the "oracle") runs the Perl on public test data, and the Python outputs are compared with the oracle's.

## Perl variants

The oracle image (`tests/oracle/Containerfile`) installs these copies of the Perl side by side:

| Variant | Source | Use |
| --- | --- | --- |
| `r997` | GitHub release r997 (February 2016), checksum-verified | What users run; the behavioural baseline. |
| `r997-tiebreak` | `r997` plus `tests/oracle/r997-tiebreak.patch` | The oracle for exact-match tests. |
| `main`, `devel` | `bahlolab/linkdatagen` branch heads, pinned by commit | Reference for features r997 lacks (HaplotypeCaller, multi-sample VCF). |

r997 picks between SNPs of equal heterozygosity, and orders SNPs at the same position, by Perl's hash order, which changes from run to run. Python cannot reproduce that order. The tie-break patch changes only those two sort comparisons: equal heterozygosity is broken by position, and equal position by SNP name. The Python port uses the same rule, so its outputs can match `r997-tiebreak` exactly.

## Test data

`scripts/fetch_data.py` downloads the public data listed in `tests/oracle/datasets.toml` and verifies each checksum:

- The Affymetrix 6.0 test family distributed with LINKDATAGEN.
- The Smith et al. (2011) exome VCFs and Illumina FinalReports for families A, T and M, with pedigrees reconstructed from the paper (`tests/oracle/pedigrees/README.md`).
- The hg19 annotation files these need.

Downloads are stored outside the repository, in `$PYLINKDATAGEN_CACHE` (default `~/.cache/pylinkdatagen`), and are never committed.

## Running the oracle

```sh
uv run scripts/fetch_data.py          # about 370 MB, once
uv run scripts/oracle.py build        # needs podman with at least 8 GB of memory
uv run scripts/oracle.py run          # every scenario, r997 and r997-tiebreak
uv run scripts/oracle.py compare r997/seed0 r997-tiebreak/seed0
uv run scripts/oracle.py golden       # refresh tests/oracle/golden.json
```

Scenarios are defined in `tests/oracle/scenarios.toml`. Each run writes a `manifest.json` with the SHA-256 of every output file, raw and with lines sorted, plus wall time and peak memory for each step. `tests/oracle/golden.json` holds the `r997-tiebreak` manifests and is committed, so a test can confirm that a regenerated oracle matches.

### In CI

The `Oracle` workflow (`.github/workflows/oracle.yml`) runs the tests marked `oracle` on pull requests that touch the code, tests or oracle scripts. It caches the downloaded archives, keyed on `tests/oracle/datasets.toml`, and the `r997-tiebreak` outputs, keyed on everything under `tests/oracle/` plus `scripts/oracle.py`. On a cache hit it skips the container build and the Perl. Scenarios run one at a time, because the largest peaks at about 4.2 GB. Once a week, and when it is started by hand with `fresh` set, the workflow ignores the output cache, rebuilds the image and reruns the Perl, so a change in the base image shows up as a mismatch with `golden.json`.

## Comparing on VCF data

r997 cannot read version-2 annotations, and its `vcf2linkdatagen.pl` handles VCFs differently from the port's reader, so `linkdatagen run` is compared in a different way: the port's called genotypes are given to `linkdatagen.pl -data m`, and both programs start from the same markers. `scripts/oracle_vcf.py` does both halves:

```sh
uv run scripts/oracle_vcf.py inputs --ped fam.ped --vcf calls.vcf.gz --annot annot.tsv.gz \
    --pop CEU --regions 22,X --out in
# run r997-tiebreak on in/ (see the script's docstring), and linkdatagen run --sex-check off on the same VCF
uv run scripts/oracle_vcf.py compare --perl perl --port port --names in/names.tsv
```

Run the port side with `--sex-check off`. Under the default `warn` the port sets the X calls of genotyped individuals of unknown sex missing, which r997 does not do (divergence 37), so the outputs would differ beyond divergence 4. With no such individual `off` and `warn` give the same outputs.

`inputs` writes a universal-format annotation and a BRLMM call file, with alleles A and B swapped so that r997 reads the same allele-B frequencies as the port. Computing allele-A frequencies as 1 - B would change the last bit of some heterozygosities and flip ties in marker selection. `compare` checks every r997 output against the port's after undoing the swap and the synthetic marker names. Differences that come from documented divergences are reported, not failed. Divergence 4 is the one that shows up: when it changes the last marker chosen on a chromosome, those markers are left out of the MERLIN and PLINK comparisons and the rest is still checked.

On Milton, `scripts/annotation/compare_r997_trio.sbatch` runs the whole comparison on the 1000 Genomes CEU trio from `validate_1kg_trio.sbatch`, using the oracle image converted to an apptainer image. Build that image for `linux/amd64`, since Milton cannot run an arm64 image built on a Mac.

`scripts/annotation/release_annotation.sbatch` builds the genome-wide GRCh38 annotation for a release from the same inputs, at the release tag. It takes the header date from the commit time, and the gzip writer stores no time or file name, so two builds at one commit with the same zlib give the same file. If you give it an earlier build, it reports the header diff and whether the data rows are identical. The release asset is that file and its SHA-256.

## Illumina FinalReports

`linkdatagen run --finalreport` is compared with the `-data i` scenarios `illumina_famA_610` and `illumina_famT_610` (the Smith et al. families A and T on the Illumina 610 chip). `tests/test_finalreport_oracle.py` runs the port on the typed individual's FinalReport and the original `annotIllumina/annot610.txt`, with `--sex-check off`, and compares it with the cached r997-tiebreak outputs. The tests carry the `oracle` marker and skip when `uv run scripts/fetch_data.py` and `uv run scripts/oracle.py run` have not filled the cache.

The port differs from r997 in two ways that change which markers are binned. It drops markers that no sample has a call at (divergence 44) and the X pseudoautosomal markers (divergence 17), so its selected markers are not identical to r997's. The test therefore removes those markers from r997's `orderedSNPs.txt` and requires the rest to match line by line. It requires the pedigree and Mendel tables to match byte for byte. It requires at least 98% of r997's selected markers to be selected by the port too (98.9% in both families). For every marker that both programs wrote, it compares the PLINK map line and genotype, and the MERLIN allele frequencies.

The synthetic tests in `tests/test_finalreport_run.py` run without the oracle cache. They cover sample matching, a missing sample, a SNP absent from the annotation, a mislabelled file and each stop.

## Loading the PLINK files into PLINK

A byte-for-byte match with r997 cannot catch a fault that r997 shares, so `scripts/plink_check.py` loads `plink.ped` and `plink.map` into PLINK 1.9 and plink2:

```sh
uv run scripts/plink_check.py --plink run/plink --mendel
```

Each PLINK reads the text files, converts them to its binary format and exports them back to text. If PLINK reports an error or a warning, the check fails. If the export changes any pedigree field, marker or call, the check also fails. A heterozygous call on a male X chromosome is one fault that it catches. Give `--mendel` for a run that removed Mendel-error SNPs. If PLINK 1.9 `--mendel` then finds an error in a trio, the check fails. `tests/test_writers_oracle.py` runs the check on the port's PLINK files for each oracle scenario, and `tests/test_plink_check.py` runs it on small synthetic trios. Both skip unless `plink` (version 1.9) and `plink2` are on `PATH`. The Oracle workflow and the Ubuntu legs of the CI test job install the Ubuntu `plink1.9` and `plink2` packages. They link `plink1.9` as `plink`, so these tests run there. On macOS they still skip.

## Running the generated MERLIN scripts

`linkdatagen run` writes `.in` scripts and a README for MERLIN, and a new user follows them as written. `tests/test_merlin_scripts.py` checks that this works. It simulates (with `scripts/simulate_family.py`, which the [tutorial](tutorial.md) also uses) a three-generation family of 14 (two untyped founders) over chromosomes 1, 2 and X with a fixed seed. It plants a fully penetrant dominant trait on chromosome 1 and an X-linked recessive trait on X, and gives each its own output folder, as the README advises. A few genotype errors that obey Mendel's laws but imply double recombinants are also planted in one child on chromosome 2. The test copies `param.tbl` from the README's example line, runs every per-chromosome script and the genome script with `bash -e`, and makes these checks:

- Every script exits 0, and `-e` makes a failure in the middle of a script count.
- A parametric LOD table exists for chromosomes 1, 2 and X, from both the per-chromosome and the genome scripts.
- The highest LOD lies inside the planted segment on the planted chromosome, within one site spacing (0.1 cM). Every other chromosome scores at least 0.5 lower.
- MERLIN's `--error` step flags the planted errors, and pedwipe sets them to missing in the files the analysis reads.

The tests skip unless `merlin`, `minx` and `pedwipe` are on `PATH`. MERLIN's licence does not allow it to be redistributed, so `scripts/build_merlin.sh` downloads the MERLIN 1.1.2 source, checks its SHA-256 and builds it. Where `char` is signed (x86-64, and Apple clang on any machine), modern compilers reject one constant in pedstats' PDF writer, so the script builds with `-Wno-narrowing`. That works with both GCC and clang:

```sh
bash scripts/build_merlin.sh ~/.local/merlin
PATH=~/.local/merlin:$PATH uv run pytest tests/test_merlin_scripts.py
```

The Ubuntu legs of the CI test job run the same script and keep the binaries in the Actions cache.

`tests/test_tutorial.py` runs the shell blocks of the [tutorial](tutorial.md) as written, in a temporary directory, with the local checkout in place of the remote install and the clone. Blocks that need the network, credentials, somalier or Slurm carry a marker comment on the page and are skipped, and the Slurm scripts are only checked to parse. The install is rebuilt on every run (`--reinstall`, because uv otherwise reuses a cached build of a local folder) and uses the versions pinned in `uv.lock`, exported as constraints. The run needs MERLIN on `PATH` and the network, because uv fetches the tool's dependencies and the scripts' inline dependencies from PyPI. The two end-to-end tests skip without MERLIN, without uv, or when a connection to PyPI cannot be opened, so the same CI step covers them.

Things MERLIN does that the scripts depend on:

- Names in `param.tbl` match the affection status case-insensitively. So the README's `Disease` matches the `A disease` line in the per-chromosome `.dat` files.
- pedwipe writes `wiped.dat`, `wiped.ped` and `wiped.freq` in the working directory. It moves the affection status after the markers in both files, which MERLIN reads correctly.
- MINX labels X as chromosome 999 in its tables, and warns that `--extended` is undefined. The warning does no harm.
- MINX analyses a person of unknown sex as a female. Its tables still come out, but a male of unknown sex loses information.

## LOD scores across builds

Matching files show that the port reproduces r997, but not that a new build gives the same linkage results. `scripts/lod_check.py` checks that on the Smith et al. (2011) families. r997 runs on hg19 with the HapMap II annotation. Its calls are then lifted to GRCh38 and kept where the position and alleles match the GRCh38 annotation, and `linkdatagen run` prepares them with that annotation. Both sides therefore share their genotypes, and only the build, marker panel and genetic map differ. MERLIN scores each autosome under a fully penetrant model: recessive for families A and T, dominant for family M. The script then compares the maximum LOD and the intervals within 0.1 of it.

On Milton, `scripts/annotation/lod_check_smith.sbatch` runs the check for all three families and writes `lod_smith/report.md`. The pedigrees are reconstructions (`tests/oracle/pedigrees/README.md`), so the check measures agreement between builds, not the published LOD scores. On the first run (November 2026), each family's maximum LOD agreed to 0.001 and reached its pedigree's ceiling: 1.204 for A, 1.504 for T and 0.301 for M. The peak intervals overlapped with a Jaccard index of 0.92 (A), 0.97 (T) and 0.93 (M).

## Multi-generation WGS families

The CEU trio has only two meioses and its calls come from a phased panel with no depth, quality or missing calls. Two public sources of larger families fill that gap:

- The CEPH 1463 Platinum Pedigree (Porubsky et al. 2025), whose open-access members are on AWS Open Data. Its joint-called GRCh38 VCFs come from HiFi DeepVariant with GLnexus (22 members over four generations) and from Illumina DRAGEN (11 members over three), with depth, genotype quality, filters and no-calls as real pipelines write them. The other six members are not in the open-access files and are left out of the pedigree.
- Three 1000 Genomes families with three sequenced generations, one CHS and two MXL (`tests/oracle/pedigrees/kg_*.ped`), which test populations other than CEU.

`scripts/annotation/families_prep.sbatch` downloads and prepares the data, and `scripts/annotation/validate_families.sbatch` runs seven cases as a Slurm array: each Platinum Pedigree call set with and without `--absent-as-ref`, and each 1000 Genomes family. Every case runs the port genome-wide and compares it with `r997-tiebreak` on chromosomes 22 and X as above. It then runs pedstats and MERLIN (MINX on X) error checks. It also runs `plink_check.py --mendel` on the genome-wide PLINK files. The 22-member pedigree is too large for MERLIN as a whole, so it is checked as three sub-pedigrees: the first three generations, and each fourth-generation sibship with its parents.

The Platinum Pedigree also publishes which of the parents' haplotypes each third-generation child inherited along the genome. `scripts/family_check.py plant` uses that table to give the children a dominant trait carried by one of the father's haplotypes in one segment, and a recessive trait carried by one haplotype from each parent in a segment on another chromosome. Under a fully penetrant model MERLIN's LOD reaches its maximum wherever the affected children share the same inheritance pattern, which the table also gives, so the check passes when the planted segment is in a peak within 0.1 of the maximum and the peaks overlap those segments with a Jaccard index of at least 0.8. This tests marker selection, genetic positions and the MERLIN files against a known answer. A final report step collects every case into `families/report.md`, with marker counts and the genotype concordance of the two Platinum Pedigree call sets.

On the first full run (November 2026), all seven cases matched `r997-tiebreak` on chromosomes 22 and X apart from divergence 4. In all four Platinum Pedigree cases the maximum LOD was at the planted locus: 1.204 for the dominant trait, with a Jaccard index of 0.95, and 0.977 for the recessive trait, with a Jaccard index of 0.88 to 0.96. The DeepVariant and DRAGEN genotypes disagreed at between 1 and 6 in 10,000 markers called by both.

On 9 December 2026 the two `--absent-as-ref` Platinum Pedigree cases were run again on commit 32f1919. That commit includes the evidence-based filling of PR #52. A sample with a `--callable` BED is filled only inside its BED. A sample without a BED is filled only within `--absent-window` of its own usable calls. These cases had no BEDs, so the rerun tested the window rule only. The BED rule is tested under [Calling routes](#calling-routes). The rerun used the pass criteria of the November run: a match with `r997-tiebreak` apart from divergence 4, and the maximum LOD at each planted locus. It passed. The DeepVariant case called 10,664,751 markers (10,665,551 in November) and selected 11,867. The DRAGEN case called 10,633,535 markers (10,634,845 in November) and selected 11,865 (11,866 in November). The planted-trait maximum LOD and Jaccard values were identical to the November run. The comparison with `r997-tiebreak` on chromosomes 22 and X still differed only by divergence 4, and the MERLIN and MINX unlikely-genotype counts did not change.

## Calling routes

The family cases above use joint-called VCFs only. `scripts/annotation/validate_routes.sbatch` tests the other two routes in [Linkage from whole-genome sequencing](wgs.md) on chromosome 22 of the Platinum Pedigree. It reads the public Illumina GRCh38 BAMs of the first three generations and calls them in three ways:

- with the documented `bcftools mpileup | bcftools call` commands,
- as GATK HaplotypeCaller gVCFs,
- as DeepVariant gVCFs.

It also writes a mosdepth callable BED for each member.

The script then runs `linkdatagen run` on each route. It also runs it three times on the DRAGEN joint VCF: alone, with `--absent-as-ref`, and with `--absent-as-ref` and the callable BEDs. It compares the genotypes of every route with the DRAGEN calls and with the pedigree's small-variant truth set. The truth set covers the second and third generations (7 members) and is read inside its high-confidence regions with `--absent-as-ref`. DRAGEN is one of the sources of the truth set, so the agreement of the DRAGEN routes with it is not independent.

Only 10 of the 11 open-access members have a BAM. The GRCh38 BAM of NA12890 is missing from the public bucket, although its index and checksum are present. NA12890 therefore stays in the pedigree untyped for the routes made from BAMs.

On the first run (November 2026), the mpileup commands worked as written. The table gives the results on chromosome 22. Discordance is the share of genotypes that differ between two call sets. For the truth set, the table gives its range over the 7 members.

| Route | Samples | Markers called | Mendel errors | Markers selected | Discordance with truth set (per 10,000) |
|---|---:|---:|---:|---:|---:|
| DRAGEN joint VCF | 11 | 70,122 | 32 | 228 | 0.5 to 3.1 |
| DRAGEN, `--absent-as-ref` | 11 | 147,307 | 32 | 229 | 1.8 to 3.1 |
| DRAGEN, `--absent-as-ref` and BEDs | 11 | 147,412 | 32 | 229 | 1.7 to 3.0 |
| bcftools mpileup | 10 | 148,287 | 217 | 229 | 10.3 to 13.7 |
| HaplotypeCaller gVCFs | 10 | 145,209 | 104 | 229 | 5.8 to 8.7 |
| DeepVariant gVCFs | 10 | 147,228 | 71 | 229 | 2.2 to 3.7 |

At the markers that DRAGEN also called, the discordance with DRAGEN was 0.2 to 1.6 in 10,000 for both gVCF routes. For mpileup it was 5.6 to 10.1 in 10,000. The DeepVariant gVCFs agreed with the truth set about as well as the DRAGEN routes. This was so although their reference blocks carry `MIN_DP` and no `DP`, so the run applied no depth threshold to them. Since then `--min-dp` applies to `MIN_DP` on such blocks, so these DeepVariant gVCF results predate the current code; issue #88 tracks the rerun. The HaplotypeCaller gVCFs had about three times the discordance of the DeepVariant gVCFs. mpileup had the most discordance and the most Mendel errors. These results support the order of the routes in the WGS guide.

The callable BEDs filled 204 more genotypes than the default 10 kb window, with the same discordance. The default window is therefore sufficient for a 30x family VCF.

`scripts/annotation/time_gvcf.sbatch` times the VCF reader with `scripts/time_read_vcf.py`. It uses Google's public DeepTrio WGS gVCFs for the Genome in a Bottle trio HG002, HG003 and HG004. It reads each case twice, and it also reads the chromosome 22 gVCFs and the DRAGEN VCF from the routes above. One genome-wide gVCF of 90 million records took about 22 minutes and 32 GB to read. After a `bcftools view -T` prefilter, the same file took 10.5 minutes and gave the same calls. The WGS guide gives the prefilter commands. The reader handled 66,000 to 68,000 gVCF records per second, and its memory use was the same for one sample and for three.

## When the Perl changes

r997 is the release users run and is not expected to change. The `main` and `devel` branches are pinned by commit in the Containerfile. If a new Perl release appears, or a pinned branch is moved forward, the oracle is rebuilt, every scenario is rerun, `golden.json` is regenerated, and any change in output is either matched in the port or added to [Differences from the Perl](divergences.md). The pinned versions and the date of the last full comparison are recorded on the [Credits](credits.md) page.

## Divergence tests

Each test that checks an entry in [Differences from the Perl](divergences.md) is marked `@pytest.mark.divergence(n)`. `tests/test_divergences.py` fails if an entry marked Done has no such test, or a test is marked with an entry that is not Done, so the register and the tests cannot drift apart.
