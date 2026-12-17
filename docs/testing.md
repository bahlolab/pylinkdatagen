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

`inputs` writes a universal-format annotation and a BRLMM call file, with alleles A and B swapped so that r997 reads the same allele-B frequencies as the port. Computing allele-A frequencies as 1 - B would change the last bit of some heterozygosities and flip ties in marker selection. `compare` checks every r997 output against the port's after undoing the swap and the synthetic marker names. Differences that come from documented divergences are reported, not failed. The `.in` scripts and READMEs are divergence 61: `compare` reports them as known divergences when the lines that run the analysis are r997's lines and the README differs only in its advice on pasting the lines. Divergence 4 is the one that shows up: when it changes the last marker chosen on a chromosome, those markers are left out of the MERLIN and PLINK comparisons and the rest is still checked.

On Milton, `scripts/annotation/compare_r997_trio.sbatch` runs the whole comparison on the 1000 Genomes CEU trio from `validate_1kg_trio.sbatch`, using the oracle image converted to an apptainer image. Build that image for `linux/amd64`, since Milton cannot run an arm64 image built on a Mac.

`scripts/annotation/release_annotation.sbatch` builds the genome-wide GRCh38 annotation for a release from the same inputs, at the release tag. With `BUILD=GRCh37` it builds the GRCh37 annotation instead (see [Building the annotations](annotations.md)). It takes the header date from the commit time, and the gzip writer stores no time or file name, so two builds at one commit with the same zlib give the same file. If you give it an earlier build, it reports the header diff and whether the data rows are identical. The release asset is that file and its SHA-256.

## Illumina FinalReports

`linkdatagen run --finalreport` is compared with the `-data i` scenarios `illumina_famA_610` and `illumina_famT_610` (the Smith et al. families A and T on the Illumina 610 chip). `tests/test_finalreport_oracle.py` runs the port on the typed individual's FinalReport and the original `annotIllumina/annot610.txt`, with `--sex-check off`, and compares it with the cached r997-tiebreak outputs. The tests carry the `oracle` marker and skip when `uv run scripts/fetch_data.py` and `uv run scripts/oracle.py run` have not filled the cache. The scenarios `illumina_famT_610_minmaf_exact` (`-minMAF 0.25`), `illumina_famT_610_maf_range_exact` (`-minMAF 0.1 -maxMAF 0.4`), and `illumina_famT_610_maf_boundary_exact` (`-minMAF 0.07 -maxMAF 0.33`, thresholds whose complements are not exact in floats) check `--min-maf` and `--max-maf` on the `_exact` annotation, byte for byte, with the same exceptions as the other `_exact` scenarios.

The port differs from r997 in two ways that change which markers are binned. It drops markers that no sample has a call at (divergence 44) and the X pseudoautosomal markers (divergence 17), so on the whole annotation its selected markers are not identical to r997's. The whole-annotation runs (families A and T, and T with probe IDs) therefore make these checks. After removing those markers from r997's `orderedSNPs.txt`, the rest must match line by line, and the pedigree and Mendel tables must match byte for byte. For every marker that both programs wrote, the PLINK map line and genotype and the MERLIN allele frequencies must match. At least 98% of r997's selected markers must be selected by the port too. Both programs fix the bin edges at multiples of the bin size from 0 cM, and a bin's choice depends only on the markers in it and on the last marker chosen before it (through the minimum distance). So a marker that only r997 bins can change the choice in its own bin, and in a later bin only if the last choice before that bin differs between the programs. The test walks each chromosome's bins in order and requires the two programs to choose the same marker in every bin that holds no such marker, follows a bin where the last choices agree, and is not within two bins of the chromosome's last marker (divergence 4). At least 75% of r997's selected markers must lie in such bins (80% in family A, 90% in family T and in T with probe IDs), so the check cannot pass with little compared. The exact comparison below covers the rest.

The exact comparison uses the scenarios `illumina_famA_610_exact`, `illumina_famT_610_exact` and `illumina_famT_probe_ids_exact`. In each, `tests/oracle/exact_annot.pl` first removes from the annotation every marker that no pedigree sample has a call at, and the X markers inside the build 37 pseudoautosomal regions. A call is a row of an rs-named SNP in a FinalReport named in the family's `.wsl` file, for a sample whose ID is an individual ID in the family's pedigree, whose two Top alleles are not an insertion or deletion and are recoded against the annotation's `SNP_type` as the port recodes them (`lo lo`, `lo hi` or `hi hi` of the two alleles, complemented when out of order). A `--`, a half call, a single base and a pair that is not the SNP's alleles are not calls. A marker with no row at all has no call either, and a marker with an insertion or deletion row in any such sample is dropped, as `run` drops it for every sample. The list follows the family's own data. The script reads the files as `run` does: the data start at a line beginning with `[Dat`, blank lines before the column header are skipped, the SNP and Top-allele columns are found by name (it stops when one is missing), samples are told apart by the `Sample ID` column, and a file without that column is one sample named from the file name. Gzip and bzip2 files are told by their first bytes. `tests/test_exact_annot.py` runs the script with the host `perl` on a tiny annotation and FinalReports (a half call, a mismatched pair, an insertion row, a sample outside the pedigree, a repeated header, a two-member gzip file, a bzip2 file and a file with CR line ends) and checks the markers it keeps. It reads the same files with the port's reader and requires the port to keep the same markers. These tests need `perl` with the IO::Compress modules, which are core modules, so any system perl and the oracle container have them. The whole-annotation tests take the markers that only r997 bins from this derivation: the whole annotation minus the `_exact` scenario's annotation. r997 then bins the same markers as the port. The port reads the annotation that r997 read, from the cached oracle run (as for the probe ID scenario below), not a copy made by the test. `tests/test_finalreport_oracle.py` then requires every output to match byte for byte, with these exceptions, each documented and tested on its own:

- Divergence 4. The port bins the last marker of a chromosome with its neighbours, and r997 bins it alone, so the last bin of a chromosome can select other markers. The byte comparison runs the port with r997's rule (`last_marker_alone`, patched into the `run` pipeline for the test). Separately, the test runs the port as it is, and requires the selected markers to differ from r997's only within two bins of a chromosome's last marker, and every MERLIN file of a chromosome with the same selection to match r997's.
- Divergence 50. `selectedSNPs.txt` is compared as a set of lines, because r997 writes it in hash order.
- Divergence 49. r997's `chrX_SNPs.txt`, `chrY_SNPs.txt` and `chrMT_SNPs.txt` have no counterpart. `MendelErrorsPerSNP.txt` differs by the Y markers that have a call, and `chrY_CallRatePerSample.txt` is empty in the port.
- Divergence 45. `genotypeCallRateHomHetMiss.txt` counts the rows of the FinalReport in r997 and the called annotation markers in the port.
- Divergence 61. The `.in` scripts and the `README.txt` files are left out of the byte comparison. `tests/test_writers_oracle.py` checks the scripts: r997 moves `param.tbl`, the port does not, and the lines that run the parametric analysis are equal to r997's, in order, after the last error check. The README must be r997's once the advice on pasting the lines is swapped back. `tests/test_writers.py` pins the full text of the port's scripts without MERLIN, and `tests/test_merlin_scripts.py` runs them (see below).
- Divergence 47, in the probe ID scenario only. The `.ped` files are left out of the byte comparison. The test compares the port's genotypes with those r997 wrote for the same markers when probe IDs equal the rs names (`illumina_famT_610_exact`).

The port also writes `chrX_HetRatioPerSample.txt`, `populationFit.txt`, `relatedness.txt` and `run.json`, which r997 has no counterpart of. The test requires exactly these files in addition, and exactly the three marker tables of divergence 49 missing.

The same file also converts `annot610.txt` with `linkdatagen annot convert-legacy` and runs both families again with the converted annotation. It requires every output except `orderedSNPs.txt` and `run.json` to be byte for byte the same as the run with the original annotation, which includes the selected markers and the MERLIN and PLINK files. In `orderedSNPs.txt` only the allele column and the printed text of the cM and frequency (not their values) may differ, and in `run.json` only the `annotation` key. The run takes the original frequencies back exactly from the converted file's decimal text, so ties in marker selection break the same way; [Linkage from Illumina FinalReports](finalreport.md#original-and-converted-annotations) explains this.

The synthetic tests in `tests/test_finalreport_run.py` run without the oracle cache. They cover sample matching, a missing sample, a SNP absent from the annotation, a mislabelled file, version-2 array annotations and each stop.

## Population tests

`--pop-het-test` and `--best-pop-test` are compared with the scenarios `illumina_famT_610_pophet_exact`, `illumina_famA_610_pophet_exact`, `illumina_famT_610_bestpop_exact` and `illumina_famA_610_bestpop_exact`. Each reads the Smith et al. FinalReport of the one typed individual (T-1, a male, and A-7, a female) with the annotation that `exact_annot.pl` derives, so r997 and the port test the same markers. r997 runs with `-binsize 0` and `-MendelErrors keep`, so it has removed no marker and wiped no genotype before its test, which is what the port's test sees in every run (divergences 2 and 14). The first scenario runs the four `-popHetTest` modes in separate output folders. The `bestpop` scenarios first drop the markers that lack a frequency for any population, because the port tests only markers that have a frequency for `--pop`.

`tests/test_pop_tests_oracle.py` runs the pipeline on the same inputs and requires `popHetTest.txt`, `popHetTestDetails.txt` and `bestPopTest.txt` to match r997 line by line. Three differences are allowed. The port's files end with a newline and r997's do not. The first line of `bestPopTest.txt` names the port's option. The details table ends with notes, and the port words two of them differently or leaves them out. The tests carry the `oracle` marker.

The synthetic tests in `tests/test_pop_tests.py` run without the oracle cache. They check hand-computed chi-squares, the window, a male's X chromosome, the best population and the tables. They also run `linkdatagen run` on a family whose every marker is in the window, with a Mendel error that `--mendel removeSNPs` removes and `--mendel removeGPF` wipes, to show that the tests are unaffected (divergences 2 and 14).

## Founder allele frequencies

`tests/test_freq_oracle.py` compares `alleleFreqs.txt` with the file that r997 writes for `-freq`, and requires every byte to match. The scenarios `affy_freq_keep` and `affy_freq_regions` run r997 on a pedigree whose genotyped individuals include founders (`tests/oracle/pedigrees/affy_founders.ped`, a male and two females), so the counts are not all zero. One keeps Mendel errors and the other removes them and keeps only chromosomes 1, 22 and X. `affy_freq_pophet` is the existing `-freq` scenario, in which no founder is genotyped, so it checks the `NA` rows. The port's counts come from `founder_counts` on the same markers and genotypes that the other oracle tests use. `tests/test_freq.py` tests the counts on small cases, including the hemizygous male X rule that the oracle data never reaches, because r997 sets a heterozygous male X call missing before it counts.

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

`tests/test_merlin_scripts.py` also checks how the scripts keep their files apart (divergence 61). The three chromosome scripts run at the same time in one folder, and their LOD tables equal those of a run one after the other. Without `param.tbl`, a script run with `bash -e`, `sh -e` or `tcsh -f -e` exits with a non-zero status, prints a message that names the file and leaves every file in the folder unchanged. A script runs again after a failed run left its `wipe_...` folder behind, and the genome script runs for a run with autosome markers only and for one with X markers only (divergence 63). The missing-`param.tbl` tests need no MERLIN. When `tcsh` is installed, the scripts also run under `tcsh -f -e` and give the same tables.

The tests skip unless `merlin`, `minx` and `pedwipe` are on `PATH`. MERLIN's licence does not allow it to be redistributed, so `scripts/build_merlin.sh` downloads the MERLIN 1.1.2 source, checks its SHA-256 and builds it. Where `char` is signed (x86-64, and Apple clang on any machine), modern compilers reject one constant in pedstats' PDF writer, so the script builds with `-Wno-narrowing`. That works with both GCC and clang:

```sh
bash scripts/build_merlin.sh ~/.local/merlin
PATH=~/.local/merlin:$PATH uv run pytest tests/test_merlin_scripts.py
```

The Ubuntu legs of the CI test job run the same script and keep the binaries in the Actions cache.

`tests/test_tutorial.py` runs the shell blocks of the [tutorial](tutorial.md) as written, in a temporary directory, with the local checkout in place of the remote install and the clone. Blocks that need the network, credentials, somalier or Slurm carry a marker comment on the page and are skipped, and the Slurm scripts are only checked to parse. The install is rebuilt on every run (`--reinstall`, because uv otherwise reuses a cached build of a local folder) and uses the versions pinned in `uv.lock`, exported as constraints. The run needs MERLIN on `PATH` and the network, because uv fetches the tool's dependencies and the scripts' inline dependencies from PyPI. The two end-to-end tests skip without MERLIN, without uv, or when a connection to PyPI cannot be opened, so the same CI step covers them.

Things MERLIN does that the scripts depend on:

- Names in `param.tbl` match the affection status case-insensitively. So the README's `Disease` matches the `A disease` line in the per-chromosome `.dat` files.
- pedwipe writes `wiped.dat`, `wiped.ped` and `wiped.freq` in the working directory, with no option to rename them, so each script runs it in a folder of its own. It moves the affection status after the markers in both files, which MERLIN reads correctly.
- MINX labels X as chromosome 999 in its tables, and warns that `--extended` is undefined. The warning does no harm.
- MINX analyses a person of unknown sex as a female. Its tables still come out, but a male of unknown sex loses information.

## LOD scores across builds

Matching files show that the port reproduces r997, but not that a new build gives the same linkage results. `scripts/lod_check.py` checks that on the Smith et al. (2011) families. r997 runs on hg19 with the HapMap II annotation. Its calls are then lifted to GRCh38 and kept where the position and alleles match the GRCh38 annotation, and `linkdatagen run` prepares them with that annotation. Both sides therefore share their genotypes, and only the build, marker panel and genetic map differ. MERLIN scores each autosome under a fully penetrant model: recessive for families A and T, dominant for family M. The script then compares the maximum LOD and the intervals within 0.1 of it.

On Milton, `scripts/annotation/lod_check_smith.sbatch` runs the check for all three families and writes `lod_smith/report.md`. The pedigrees are reconstructions (`tests/oracle/pedigrees/README.md`), so the check measures agreement between builds, not the published LOD scores. On the first run (November 2026), each family's maximum LOD agreed to 0.001 and reached its pedigree's ceiling: 1.204 for A, 1.504 for T and 0.301 for M. The peak intervals overlapped with a Jaccard index of 0.92 (A), 0.97 (T) and 0.93 (M). This first run used the annotation from before the panel filter for multiallelic and structural variants (issue #9). The rerun on the filtered annotation, which is the one in the releases, gave maximum LODs of 1.204 (r997 on hg19) and 1.203 (port on GRCh38) for A, 1.504 and 1.504 for T, and 0.301 and 0.301 for M, and peak Jaccard indices of 0.919 (A), 0.911 (T) and 0.928 (M). For T, the chromosome 7 peak at 1 to 4 Mb became narrower, with a maximum of 1.427 on GRCh38 against 1.487 on hg19.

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

## Gene-drop simulation

The checks above use real families with a known answer. They show that a true locus is found in those families. They do not measure how often the pipeline excludes a true locus, or reports a locus where there is none, once genotypes carry errors and missing calls and the model is only partly right. `scripts/gene_drop.py` measures that without the Perl. It drops founder haplotypes from a phased panel through a pedigree, writes the members' genotypes as a VCF, runs `linkdatagen run` and the MERLIN scripts that it writes, and counts. The code is in `scripts/gene_drop.py` (the steps), `scripts/gene_drop_sim.py` (pedigrees, inheritance, errors and VCF) and `scripts/gene_drop_report.py` (the report). `scripts/annotation/gene_drop.sbatch` runs it as Slurm arrays. All seeds come from the scenario name, the replicate and the chromosome, so a rerun gives the same numbers.

### What it simulates

Founders are unrelated samples of one population (CEU by default) from the phased 1000 Genomes 30x panel, read at the sites of the GRCh38 annotation only. Each founder gets two haplotypes drawn without repeats from that pool. The haplotypes are passed down the pedigree with crossovers at one per Morgan on the deCODE maps. The paternal meiosis uses the male map, the maternal one the female map, and the X chromosome uses the female map with no recombination in male meioses. The simulation draws the locus first: it chooses which parental haplotype each meiosis passes on at the locus, and then draws crossovers outwards from it, which is exact for a process without interference.

There are four pedigrees (`scripts/gene_drop_sim.py`):

| Family | Members | Typed | Shape |
| --- | --- | --- | --- |
| `dom3g` | 13 | 11 | Three generations; the two grandparents are untyped; two of their three children have a partner and three children each (two sibships) |
| `nuc` | 7 | 5 | Both parents missing; five typed siblings, three or more affected |
| `cousin` | 11 | 9 | Children of first cousins; the shared grandparents are untyped |
| `dom4g` | 20 | 16 | Four generations; the great-grandparents, one of their sons and his wife are untyped; six founders (two great-grandparents and four married in); MERLIN bit count 22 |

One haplotype of one founder carries the disease allele. Affection follows from the number of copies a member carries, with penetrance for the genotypes that cause the trait (one or two copies for the dominant locus, two for the recessive one) and a phenocopy probability for members with none. A replicate is kept only when enough typed members are affected (4 for `dom3g`, 3 for `nuc`, 2 for `cousin`, 5 for `dom4g`), as families are chosen in practice. A null replicate has no locus and gives the family a fixed affection pattern, so only the genotypes vary.

Genotypes then get errors and missing calls. An error replaces a call with another genotype: a homozygote becomes a heterozygote nine times in ten, a heterozygote becomes either homozygote, and a haploid call flips. The base setting is an error rate of 3e-4 per genotype and 1 percent missing, and the noisy setting is 1.4e-3 and 5 percent. The base rates are those the issue takes from the public calling-route validation, and the noisy setting is a stress test. Phenocopy rates are applied to members without the trait-causing genotype (no copy for the dominant locus, fewer than two copies for the recessive one, so heterozygous carriers are included), so a phenocopy rate of 0.05 makes about 5 percent of them affected. This is a stricter reading than 5 percent of the affected members.

Each scenario is analysed with MERLIN through the generated `.in` script, with a `param.tbl` that holds two models: the true model (the planted penetrances, allele frequency 0.001) and a fully penetrant model (0.0001 for no copies, 1 for the others). The script's own `--error` and `pedwipe` steps run first, as in a real analysis. The NPL result is the pairs statistic that the script already writes. For the alternative replicates it also runs `merlin --simulate` with the same model, markers and missing pattern (not for `dom4g`, where one rerun takes minutes; its null rates come from `null_dom4g`). MERLIN documents that option as a simulation under no linkage, so it gives a null rate and not power. Power is measured directly instead, as the share of replicates whose LOD at the true locus exceeds 1.5 or 3.

| Scenario | Family | Penetrance | Phenocopy | Errors, missing | Replicates |
| --- | --- | --- | --- | --- | --- |
| `dom3g_p09_f01` | `dom3g` | 0.9 | 0.01 | base | 200 |
| `dom3g_p09_f05` | `dom3g` | 0.9 | 0.05 | base | 200 |
| `dom3g_p07_f01` | `dom3g` | 0.7 | 0.01 | base | 200 |
| `dom3g_p07_f05` | `dom3g` | 0.7 | 0.05 | base | 200 |
| `dom3g_p09_f01_noisy` | `dom3g` | 0.9 | 0.01 | noisy | 200 |
| `dom3g_p07_f05_noisy` | `dom3g` | 0.7 | 0.05 | noisy | 200 |
| `nuc_p09_f01`, `nuc_p07_f05` | `nuc` | 0.9, 0.7 | 0.01, 0.05 | base | 200 each |
| `cousin_p09_f01`, `cousin_p07_f05` | `cousin` (recessive) | 0.9, 0.7 | 0.01, 0.05 | base | 200 each |
| `cousin_p09_f01_noisy` | `cousin` (recessive) | 0.9 | 0.01 | noisy | 200 |
| `null_dom3g`, `null_nuc`, `null_cousin` | each family | none (analysed as 0.9 and 0.01) | none | base | 100 each |
| `fault_dom3g` | `dom3g` | none | none | base | 30 |
| `dom4g_p09_f01`, `_p09_f05`, `_p07_f01`, `_p07_f05` | `dom4g` | 0.9 or 0.7 | 0.01 or 0.05 | base | 200 each |
| `null_dom4g` | `dom4g` | none (analysed as 0.9 and 0.01) | none | base | 100 |

The unit of work is one replicate on one chromosome. An alternative replicate runs on one autosome that carries its locus (chosen by rotating through 1 to 22), so that the run reads only that chromosome's annotation. A null replicate runs on each of the 22 autosomes and X, and the report takes the highest LOD over the 23 as its genome-wide maximum. A fault replicate runs once on all 23 chromosomes, on every tenth annotation site, which keeps a genome-wide run to a few minutes while leaving more than a million markers for the relatedness check. It runs three times from the same genotypes: unchanged, with the VCF columns of two members from different sibships swapped (the pedigree has one boy of each sibship, 8 and 11), and with the recorded sex of one girl flipped. The run counts as catching a swap when a flagged relatedness pair holds a swapped member and was not already flagged in the unchanged run of the replicate (pairs flagged there are subtracted), and a sex error when that member fails the sex check in the faulted run and not in the unchanged one. The run's own Mendel counts are a third route: the fault is caught when the faulted member has at least 20 Mendel errors in `MendelErrorsPerSample.txt` and at least 5 times the same member's count in the unchanged run. The report shows the median counts so that this rule can be judged. MERLIN's error check (`--error`, summed over the chromosomes) catches a fault when it flags more unlikely genotypes than in the unchanged run. The analyst's default `--mendel removeSNPs` removes Mendel-error SNPs before the MERLIN files are written, so the MERLIN check sees only what is left after that cleaning and is expected to miss much of a swap or sex error. The three routes are reported in separate columns.

### Running it

Prepare the founder haplotypes once per chromosome, make the plan, run the plan as an array of bundles, and aggregate. `scripts/annotation/gene_drop.sbatch` has the variables and the submit commands in its header. The scripts take every input as an argument:

```sh
E=ALL,OUT=/path/to/out,SRC=/path/to/pylinkdatagen
p=$(sbatch --parsable --array=1-23 --mem=24G --time=04:00:00 \
  --export=$E,MODE=prepare,PANEL='/path/1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz',PANEL_X=/path/1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz,SAMPLES=/path/samples.txt,ANNOT=/path/annotation.tsv.gz \
  scripts/annotation/gene_drop.sbatch)
q=$(sbatch --parsable --dependency=afterok:$p --export=$E,MODE=plan scripts/annotation/gene_drop.sbatch)
r=$(sbatch --parsable --dependency=afterok:$q --array=0-873%100 --export=$E,MODE=run scripts/annotation/gene_drop.sbatch)
sbatch --dependency=afterany:$r --export=$E,MODE=report scripts/annotation/gene_drop.sbatch
```

The panel path uses `{chrom}` for the chromosome name (1 to 22). The chromosome X file has a different name (`.v2` before `.vcf.gz`), so it is given separately as `PANEL_X`. `MAP_MAT` and `MAP_PAT` must be given together; X reads only the maternal map, as the paternal deCODE map has no X. Run a pilot first with `ALT_REPS=5,NULL_REPS=1,FAULT_REPS=1` on the plan step and a short array, and compare its run times with the estimate below. A task that fails leaves no result file, so submitting the same array again does only the missing units. The report lists planned and finished units for each scenario, and it counts a null replicate only when all 23 chromosomes are present.

The tests (`tests/test_gene_drop.py`) check the gene-drop on a small synthetic panel, annotation and map: inheritance is Mendelian on autosomes and X, the crossover count is near its expectation, a seed gives the same replicate, the error and missing rates are right, and the report counts as designed. They run MERLIN only when it is on `PATH`.

### What it reports and when it passes

`report/report.md` and `report/summary.tsv` give, for each alternative scenario and each analysis, the median LOD at the true locus, the share of readable replicates with a LOD below -2 there (false exclusion; replicates with no grid point near the locus are shown as `unread` and left out of its denominator), power at LOD 1.5 and 3 (the share of all replicates that exceed it, so an unread replicate counts as not reaching it), and the null rates from `merlin --simulate`. For each null family they give the share of replicates whose genome-wide maximum LOD exceeds 3 and exceeds 1.5. For the fault scenario they give how many replicates each check caught. Rates come with the upper end of a 95 percent Wilson interval.

The run passes when, for the true model, false exclusion is under 1 percent in every alternative scenario; when the genome-wide maximum LOD is above 3 in under 5 percent of the null replicates of each family, for the true and the fully penetrant model; and when every planted swap and sex error is caught by the relatedness or sex check, the Mendel counts or MERLIN's error check. The report says INCOMPLETE, and exits non-zero, when any planned scenario, null family or fault design has fewer finished units than planned, and it shows planned and finished counts for each. The verdict uses point estimates, as the issue does. With 200 replicates and no events the Wilson upper bound is near 2 percent, so a pass says that the rate is not above the target in this sample, not that it is proved below it.

A family of this size has a low LOD ceiling. A fully informative, fully penetrant dominant pedigree such as `dom3g` reaches about 2, and the nuclear family about 1, so a LOD above 3 is unlikely under any model. The null criterion is therefore easy to meet for these families, and the 1.5 column and the power columns carry more information.

### Cost

The first three families are cheap and their figures are estimates from the run times of the whole-genome runs above, not measurements. An alternative unit takes about 10 minutes on one CPU, including 25 `merlin --simulate` reruns, a null unit about 3.5 minutes on an average chromosome, and a fault unit about 20 minutes. The `dom4g` family is the expensive one, because MERLIN's time grows about two-fold per bit and it has 22 bits against 14 for `dom3g`. One replicate on a synthetic 110 cM chromosome (366 markers, MERLIN 1.1.2 on one core of a laptop) took 9 minutes: about 2 minutes for the `--error` and `pedwipe` steps and 7 minutes (415 seconds, 2.0 GB at peak) for the analysis the script runs, against about 20 seconds in all for `dom3g`. One `merlin --simulate` rerun took 4.3 minutes, so 25 reruns would take nearly two hours on that chromosome, and the simulation is switched off for `dom4g`. Time scales with the number of markers, so an average autosome of about 160 cM takes about 13 minutes and a whole-genome null replicate of 23 chromosomes about 5 hours. The default plan has 12,230 units: 2,200 alternative, 6,900 null and 30 fault units for the first three families (about 780 CPU hours), and 800 alternative and 2,300 null units for `dom4g` (about 175 and 500 CPU hours). The total is about 1,450 CPU hours. Most of the `dom4g` cost is its null replicates, which `REPS=null_dom4g=40` cuts to about 200 CPU hours (total about 1,150). A task needs 16 GB (a run on chromosome 1 is the largest), and a bundle of 14 units takes up to a few hours, so the script asks for 8 hours. `prepare` reads the panel once per chromosome and needs 24 GB and under 4 hours. `RERUNS` and the replicate counts change the total.

## Spread of kinship between relatives

The relatedness check flags a distant pair when its observed kinship is further from the expected value than a margin taken from the spread of true relatives. `scripts/kinship_spread.py` measures that spread. It drops founder haplotypes down a pedigree with Haldane meioses over the 22 autosomes (1 cM bins, lengths from the public deCODE sex-averaged map), adds normal estimator noise with an SD of 0.005, and reports the mean, SD and the 0.05% and 99.95% quantiles of kinship for 100,000 pairs of each relationship, with a fixed seed. It runs in a few minutes on a laptop:

```sh
uv run scripts/kinship_spread.py
```

| Relationship | Expected | Mean | SD | 0.05% | 99.95% |
| --- | --- | --- | --- | --- | --- |
| Parent and child | 0.25 | 0.2500 | 0.0050 | 0.2334 | 0.2668 |
| Full siblings | 0.25 | 0.2501 | 0.0200 | 0.1853 | 0.3150 |
| Grandparent and grandchild | 0.125 | 0.1251 | 0.0183 | 0.0655 | 0.1838 |
| Half-siblings | 0.125 | 0.1251 | 0.0146 | 0.0773 | 0.1736 |
| Avuncular | 0.125 | 0.1251 | 0.0136 | 0.0811 | 0.1697 |
| Great-grandparent | 0.0625 | 0.0626 | 0.0151 | 0.0185 | 0.1157 |
| First cousins | 0.0625 | 0.0625 | 0.0119 | 0.0260 | 0.1033 |
| Half first cousins | 0.0313 | 0.0313 | 0.0105 | 0.0011 | 0.0698 |
| First cousins once removed | 0.0313 | 0.0312 | 0.0097 | 0.0028 | 0.0658 |
| Second cousins | 0.0156 | 0.0156 | 0.0077 | -0.0073 | 0.0442 |

Over the relationships beyond the first degree the SD follows 0.0309 * kinship^0.323. The margin is the larger of 0.03 and 4 SDs of that fit, the smallest multiplier on a 0.05 grid at which no relationship has more than 0.1% of its pairs outside. The shares outside are 0.054% for grandparent and grandchild, 0.096% for great-grandparent, 0.033% for half first cousins, and under 0.01% for the others. The first-degree rows are for reference and are not part of the fit. These shares are for whole-genome coverage (3,545 cM). A pair is classified once its markers cover 1,750 cM, where the spread is wider. The script repeats the simulation on chromosomes 1 to 8 (1,744 cM; `SpanCM` counts whole 5 cM bins, so it reads slightly high) and scales the margin by the square root of 3,545 over the covered length, as `is_flagged` does with the pair's `SpanCM`. The shares outside are then 0.052% for grandparent and grandchild, 0.127% for great-grandparent, and 0.001% for half-siblings and for first cousins, against 1.7%, 1.8%, 0.16% and 0.25% without the scaling. The fit is for outbred relatives; an inbred pair uses its pedigree kinship to size the margin. The noise SD is an assumption, not a measurement of the KING-robust estimator.

## When the Perl changes

r997 is the release users run and is not expected to change. The `main` and `devel` branches are pinned by commit in the Containerfile. If a new Perl release appears, or a pinned branch is moved forward, the oracle is rebuilt, every scenario is rerun, `golden.json` is regenerated, and any change in output is either matched in the port or added to [Differences from the Perl](divergences.md). The pinned versions and the date of the last full comparison are recorded on the [Credits](credits.md) page.

## Probe IDs that differ from rs names

The legacy Illumina annotations that ship with LINKDATAGEN have the same value in `Probe_set_ID` and `rs_name`, so `illumina_famA_610` and `illumina_famT_610` cannot show divergences 9 and 47, or tell whether ties are broken by the rs name or by the probe ID. The scenario `illumina_famT_probe_ids` reads a changed copy of `annot610.txt`. Each probe ID becomes `P_` followed by the rs name with every digit d replaced by 9-d, so probe IDs sort in almost the opposite order to the rs names. Every seventh row also takes the cM and position of the row before it, which puts about 81,000 markers at tied positions. r997 writes empty `chrX_SNPs.txt`, `chrY_SNPs.txt` and `chrMT_SNPs.txt`. It matches and orders markers by `rs_name` and prints most outputs by `Probe_set_ID`, where the port prints the `rs_name` (divergence 48). The scenario `illumina_famT_probe_ids_gpf` reads the same annotation with `-MendelErrors removeGPF`, because r997 prints the `rs_name` in the wiped-genotype table.

The scenario runs through the QC, selection, writer and `linkdatagen run --finalreport` comparisons, and these match r997-tiebreak after the probe IDs in its outputs are changed back to rs names, except for the `.ped` files (divergence 47). It is not in the comparison of the early tables, because r997's own X, Y and MT tables are empty. `tests/test_readers_oracle.py` checks the port's tables against those of `illumina_famT_610` instead, with the names changed and the cM and position fields left out.

## Divergence tests

Each test that checks an entry in [Differences from the Perl](divergences.md) is marked `@pytest.mark.divergence(n)`. `tests/test_divergences.py` fails if an entry marked Done has no such test, or a test is marked with an entry that is not Done, so the register and the tests cannot drift apart.
