# How linkdatagen is tested

We test the tool in three ways. We compare its outputs with the Perl LINKDATAGEN, we run it on public families, and we simulate families with a known disease locus. All test data are public or synthetic.

## Comparison with the Perl

The outputs match the Perl exactly, except for the entries in [Differences from the Perl](divergences.md).

### Perl variants

We compare with release r997 (February 2016). If two SNPs are equally good, r997 chooses one in an order that changes from run to run. We therefore use `r997-tiebreak`, a copy that chooses by position and then by SNP name. `linkdatagen` uses the same rule.

### Array data

The tests compare every table, MERLIN file and PLINK file. They use the Affymetrix 6.0 test family of LINKDATAGEN and the families of Smith et al. (2011).

The table of scenarios on the [Credits](credits.md#validation-status) page is written by `uv run scripts/validation_report.py` from `tests/oracle/scenarios.toml`, `tests/oracle/golden.json`, the oracle Containerfile and the scenario lists of the oracle tests. Run the command again after you change a scenario, the golden file or a test that names a scenario. A docs test fails with this command in its message when the page is out of date, and `uv run scripts/validation_report.py --check` does the same check from the shell.

### Illumina FinalReports

The tests run `linkdatagen run --finalreport` on families A and T of Smith et al. (2011). The two programs use slightly different markers, because `linkdatagen` drops markers without calls and markers in the X pseudoautosomal regions. If we remove these markers from the annotation, the outputs match, except for documented differences.

### Population tests

The tests compare `--pop-het-test` and `--best-pop-test` with r997 on the same two families. The values match. Only some of the text in the tables differs.

### LOD scores from MERLIN

The oracle image also holds MERLIN 1.1.2, built by `scripts/build_merlin.sh` with the same tarball and SHA-256 check as for the tests on the host. MERLIN may not be redistributed, so the image is built on the machine that uses it (and in the oracle workflow, which caches the image as a tarball) and is never pushed to a registry. Because MERLIN runs inside the container, the LOD tier needs only podman.

`uv run scripts/oracle.py lod` runs `linkdatagen run --finalreport` on families A and T of Smith et al. (2011), with the annotation of the `_exact` scenarios, so that both programs bin the same markers. It then runs parametric MERLIN and MINX (a fully penetrant recessive model, as in `scripts/lod_check.py`) on the MERLIN files of r997 and of `linkdatagen`, and compares the two LOD tables. The tier needs the cached `_exact` runs of `uv run scripts/oracle.py run`. `--tag` names an image built with `build --tag`.

The port runs with r997's rule for the last marker of a chromosome (entry 4 in [Differences from the Perl](divergences.md)), which the tier sets in the child process as the oracle tests do. It is not an option of the tool. The four MERLIN input files (`.dat`, `.map`, `.ped` and `.freq`) must then be identical on all 22 autosomes and on X (chromosome 23), and the command stops if any chromosome differs. MERLIN is deterministic, so the LODs must be identical too. The tier scores the autosomes with MERLIN and X with MINX, as the `.in` scripts of r997 do, with the same model on each. They are identical: 12,130 markers on each side (596 on X), with a maximum LOD of 1.204 in family A and 1.504 in family T. Each family has one typed member, so the LODs on X are all 0. The command exits with an error if any LOD differs, or if a check program fails.

This tier does not compare peak intervals between genome builds. That comparison is in [LOD scores on two genome builds](#lod-scores-on-two-genome-builds).

### Comparing on VCF data

r997 cannot read the new annotations, so we give it the genotypes that `linkdatagen` called. Both programs then start from the same markers. We compared chromosomes 22 and X of seven whole-genome data sets. All outputs match, except for the last marker of a chromosome (entry 4 in [Differences from the Perl](divergences.md)).

### The two VCF readers on the same calls

r997 reads a VCF with `vcf2linkdatagen.pl`, and `linkdatagen run` reads it directly. We gave both readers the same calls. The calls come from the public high-coverage hg19 BAM files of the 1000 Genomes CEU trio (NA12878, NA12891 and NA12892). We made them with bcftools at the 509,635 markers of the GRCh37 release annotation on chromosomes 22 and X. r997 read a copy of that annotation in its own format.

The two readers gave the same genotype at 504,731 to 507,786 markers for each person, which is 99.0% to 99.6% of the markers. They gave different genotypes at no marker. The other markers fall in three groups.

- Neither reader made a call at 1,387 to 4,443 markers for each person. The most common reason is a depth below 10.
- Only `linkdatagen` made a call at 443 to 485 markers for each person. r997 skips these records because their mapping quality is below 10 (entry 40).
- Only r997 made a call at 17 to 20 markers for each person. Each of these records names an ALT allele that is not the allele of the annotation. r997 codes such a call with a table left over from another site (entry 20), and `linkdatagen` sets it missing.

The jobs are `scripts/annotation/hg19_trio_calls.sbatch` and `scripts/annotation/hg19_trio_compare.sbatch`, and `scripts/hg19_reader_compare.py` writes the table.

## LOD scores on two genome builds

We analysed the Smith et al. (2011) families with r997 on hg19 and with `linkdatagen` on GRCh38. The genotypes were the same, but the build, the markers and the genetic map differed. The highest LOD score agreed to 0.001 in each family: 1.204 (A), 1.504 (T) and 0.301 (M). The peaks overlapped with a Jaccard index (the shared part of two regions) of 0.92, 0.91 and 0.93.

Outside the peaks, the two curves differ more. We put both curves on a 50 kb grid over the autosomes. Each curve got a floor of -2, because a LOD score below -2 excludes linkage whatever its value is. The curves were more than 0.5 apart on 14.0% (A), 13.4% (T) and 5.7% (M) of the grid points.

The choice of markers is the cause. The two annotations give different genetic maps and allele frequencies, so the two programs select different markers in many 0.3 cM bins. Each program selected 6,600 to 7,600 markers in a family, and 4,200 to 4,300 of them are the same in both. Families A and T each have one genotyped child, whose parents are cousins. One heterozygous marker in that child brings the LOD score below -2 around the marker. A heterozygous marker that only one program selected therefore makes a trough in one curve only. In family M, a marker at which the two genotyped siblings share no allele lowers the score in the same way.

`scripts/lod_regions.py` shows this region by region. It joins adjacent grid points that are more than 0.5 apart into a region: 237 regions in family A, 275 in family T and 37 in family M. For each region it lists the selected markers of both programs with their genotypes. For a marker that only one program selected, it shows what the other program did with the marker.

For example, in family A on chromosome 3 from 100.5 to 109.2 Mb, the port selected three markers at which the child is heterozygous. r997 had calls at these markers and selected other markers in their bins, all homozygous. The LOD score is near 0.5 for r997 and near -1.2 for the port. The reverse occurs on chromosome 6 from 155.4 to 159.7 Mb, where only r997 selected a heterozygous marker.

Two facts hold in every region. First, the markers that both programs selected have the same genotypes, so no difference comes from the genotype reading of either program. Second, 94% to 95% of the markers that only one program selected had a call in the other program too, which selected another marker in the bin. The other 5% to 6% are markers of r997 that the 1000 Genomes panel does not hold.

The script also gives each region a label from simple rules, for example that one program selected a marker whose genotype pattern the other program does not show within 500 kb. The labels help a reader to inspect a region. They do not prove a cause. The swap of the map and the frequencies below does that.

The genome build is not the cause. We repeated the check with the GRCh37 annotation of `linkdatagen` on the same hg19 calls, with no liftover (`BUILD=GRCh37` in the job). The highest LOD scores agreed again, and the curves were more than 0.5 apart on 13.6% (A), 13.8% (T) and 5.3% (M) of the grid points. When `linkdatagen` reads the annotation of r997 itself, it writes the same MERLIN files as r997 (see [Comparison with the Perl](#comparison-with-the-perl)), so the two curves are then the same.

The genetic map is the largest cause, and the allele frequencies are the second. The annotation of r997 holds an older deCODE map. Over the autosomes it is 4.5% longer than the 2019 map (3,543 cM against 3,392 cM), so its 0.3 cM bins have other limits. The CEU frequencies of HapMap II and of 1000 Genomes phase 3 have a correlation of 0.988 and differ by 0.02 on average, which is enough to change the marker with the highest heterozygosity in a bin. `scripts/lod_swap.py annot` writes copies of the GRCh37 annotation that take the cM values of the r997 annotation, its CEU frequencies, or both. We repeated the hg19 check with each copy. The table gives the share of grid points where the curves are more than 0.5 apart, and the share of the markers that r997 selected that `linkdatagen` selected too.

| Annotation of `linkdatagen` | A | T | M | Markers of r997 also selected |
| --- | ---: | ---: | ---: | ---: |
| As released | 13.6% | 13.8% | 5.3% | 55% to 58% |
| Map of r997 | 6.6% | 5.5% | 2.1% | 75% to 77% |
| CEU frequencies of r997 | 11.4% | 12.2% | 5.5% | 68% to 69% |
| Map and CEU frequencies of r997 | 1.2% | 0.8% | 0.4% | 94% |

With the map and the frequencies of r997, the two programs differ only at the markers of r997 that the 1000 Genomes panel does not hold. The map acts through the choice of markers and not through the distances between them. When `linkdatagen` keeps its selected markers and MERLIN gets the cM values of the other map (`scripts/lod_swap.py distances`), the share changes by 0.6 percentage points at most.

## Whole-genome families

We ran the tool on the Platinum Pedigree (CEPH 1463, Porubsky et al., 2025) and on three families from the 1000 Genomes Project. The Platinum Pedigree has DeepVariant and DRAGEN calls. It also shows which haplotype each child inherited, so we can give the children a trait with a known locus.

In all four runs on the Platinum Pedigree, the highest LOD score was at the correct locus. It was 1.204 for a dominant trait and 0.977 for a recessive trait. The DeepVariant and DRAGEN genotypes differed at 1 to 6 in 10,000 markers.

## Calling routes

We compared the [ways to get calls](wgs.md#getting-calls-at-every-panel-site) on chromosome 22 of the Platinum Pedigree. The last column compares the genotypes with the published truth set.

| Route | Samples | Markers called | Mendel errors | Markers selected | Differences per 10,000 |
| --- | ---: | ---: | ---: | ---: | ---: |
| DRAGEN joint VCF | 11 | 70,122 | 32 | 228 | 0.5 to 3.1 |
| DRAGEN, `--absent-as-ref` | 11 | 147,307 | 32 | 229 | 1.8 to 3.1 |
| DRAGEN, `--absent-as-ref` and BED files | 11 | 147,412 | 32 | 229 | 1.7 to 3.0 |
| DeepVariant gVCFs | 10 | 146,938 | 62 | 229 | 2.3 to 3.4 |
| HaplotypeCaller gVCFs | 10 | 145,209 | 104 | 229 | 5.8 to 8.7 |
| bcftools mpileup | 10 | 148,287 | 217 | 229 | 10.3 to 13.7 |

The truth set uses DRAGEN calls as one of its sources, so the comparison favours DRAGEN.

## Simulated families

We simulated families from 1000 Genomes haplotypes, with genotype errors and missing calls. There were four pedigrees, with 7 to 20 members.

| Question | Result |
| --- | --- |
| How often is the true locus excluded (LOD below −2)? | With a correct model, 2 of 4,400 families |
| How often is there a LOD score above 3 without a disease locus? | 0 of 400 genomes |
| Does the tool find a sample swap? | 200 of 200 |
| Does it find a wrong sex? | 200 of 200 |
| How often does it give a false alarm? | 0 of 200 |

If the model assumes full penetrance but the trait does not have it, the true locus is excluded in 5% to 55% of families. If you are not sure, use a model with reduced penetrance.

Small families have little power. No family of 13 members or fewer reached a LOD score of 3. In the family of 20 members, up to 12.5% did.

## Relatedness check

We simulated 100,000 pairs for each relationship, to see how much kinship varies between true relatives. With whole-genome data, the check flags at most 0.1% of true pairs of any distant relationship.

## Linkage disequilibrium between selected markers

Multipoint linkage analysis assumes that the markers are in linkage equilibrium. We measured how far the selected markers are from it. For each population, `scripts/marker_ld.py` selected markers from the GRCh38 annotation. It then computed r-squared between each pair of adjacent selected markers. The genotypes were those of the 2,504 unrelated samples of the 1000 Genomes 30x panel, with only females on chromosome X. PLINK 1.9 `--r2` gives the same value for every pair. The table gives the share of pairs with r-squared above 0.1 at the default settings, in about 11,840 pairs per population.

| Population | Samples | Pairs above 0.1 | After permutation | In the larger sample |
| --- | ---: | ---: | ---: | ---: |
| AFR | 661 | 0.08% | 0 | |
| SAS | 489 | 0.25% | 0 | |
| EAS | 504 | 0.32% | 0 | |
| EUR | 503 | 0.59% | 0 | |
| CHS | 105 | 1.21% | 0.17% | 0.25% (EAS) |
| TSI | 107 | 1.44% | 0.18% | 0.58% (EUR) |
| YRI | 108 | 1.51% | 0.14% | 0.14% (AFR) |
| IBS | 107 | 1.64% | 0.18% | 0.59% (EUR) |
| CEU | 99 | 2.40% | 0.14% | 0.62% (EUR) |
| GBR | 91 | 2.94% | 0.37% | 0.48% (EUR) |
| AMR | 347 | 4.35% | 0 | |
| FIN | 99 | 4.66% | 0.25% | 0.63% (EUR) |
| MXL | 64 | 9.33% | 1.39% | 4.54% (AMR) |

"After permutation" is the share after the samples of one marker in each pair were put in a random order. It shows the part that comes from the sample size alone. "In the larger sample" measures the same markers in the unrelated samples of the superpopulation.

The linkage disequilibrium that remains is small in every population. The median r-squared is 0.002 to 0.016, and at most 0.07% of pairs are above 0.5. In AFR, SAS, EAS and EUR, fewer than 1% of adjacent pairs are above 0.1. The markers selected for one population also stay below 1% in the samples of its superpopulation, except MXL. The share is higher in the 64 to 108 samples of the population itself, partly because r-squared is noisy in a small sample.

The admixed American samples (AMR and MXL) and the Finnish samples have the most linkage disequilibrium. For a family from an admixed or founder population, use `--min-dist 0.3`. It lowers the share to 2.4% in AMR and 2.5% in FIN, and keeps about 9,600 of the 11,850 markers. The markers selected for MXL keep more: 7.0% in the 64 MXL samples and 2.9% in the AMR samples. In the European populations the longest runs of pairs above 0.1 are in two places. One is 8p23.1 (chromosome 8, 8.3 to 12.0 Mb), where a common inversion lies. The other is near the lactase gene (chromosome 2, 134.4 to 136.7 Mb).

## Mutation testing

Mutation testing checks that the tests notice a change in the code. `mutmut` makes many copies of one module, each with a small change such as `<` for `<=` or a different constant, and runs the tests against each copy. A mutant that makes a test fail is killed. A mutant that no test notices survives. It either points at a missing test or is equivalent, which means that the change cannot alter any result. Mutation testing does not run in CI.

Run it one module at a time, with the tests that cover that module, in one process. Set two keys under `[tool.mutmut]` in `pyproject.toml` to the module and its test files, and delete the cache of the previous module:

```sh
# in pyproject.toml, for example:
#   only_mutate = ["src/pylinkdatagen/selection.py"]
#   pytest_add_cli_args_test_selection = ["tests/test_selection.py"]
rm -rf .mutmut
uv run mutmut run --max-children 1
uv run mutmut results                                              # the survivors
uv run mutmut show pylinkdatagen.selection.x_bin_walk__mutmut_14   # the change of one mutant
```

The configuration runs the tests without the `oracle` and `docs` marks and starts a fresh process for each mutant (`process_isolation = "spawn"`), because polars is not safe after a fork. The working folder `.mutmut/` is ignored by git. The files `tests/test_*_mutants.py`, and the blocks marked as added for mutmut in `tests/test_selection.py` and `tests/test_writers.py`, hold the tests that kill survivors. A test that checks the `stacklevel` of a warning cannot work under mutmut, because mutmut wraps each function in a call of its own.

The score is the share of mutants that were killed or timed out. A function that no selected test reaches counts as survived. The scores of 22 December 2026 are below. Each module took 1 to 6 minutes, except `vcf.py` with about 38 minutes.

| Module | Mutants | Killed | Survived | Score |
| --- | --- | --- | --- | --- |
| `selection.py` | 300 | 297 | 3 | 99.0% |
| `qc.py` | 1,041 | 1,002 | 39 | 96.3% |
| `writers/common.py` | 204 | 204 | 0 | 100% |
| `relatedness.py` | 695 | 635 | 60 | 91.4% |
| `population_fit.py` | 472 | 448 | 24 | 94.9% |
| `writers/merlin.py` | 849 | 821 | 28 | 96.7% |
| `io/genotypes/vcf.py` | 1,759 | 1,498 | 261 | 85.2% |

Most survivors outside `io/genotypes/vcf.py` are equivalent mutants. An equivalent mutant is a change that no test can detect, because the program behaves the same. The reasons are these.

- A change to `np.errstate`, which only decides whether numpy prints a warning, or to the `stacklevel` of a warning, which only decides the file named in it.
- A change of a `dtype` argument to its default, where numpy picks the same type, and a change of `strict=True` in `zip` to its default, where both sides always have the same length.
- `selection.py`: `maintain_order` in `marker_order` and the `dtype` of `int_range` in `sort_markers`, because the sort keys are unique and the default type is `Int64`.
- `qc.py`: `<=` for `<` at the male limit and `>=` for `>` at the female limit in `infer_sex`, because a later line sets a ratio on a limit to ambiguous. Also `> 1` for `> 0` in `trio_errors` where the other factors decide first, and a division for a product where the factor is never 0.
- `relatedness.py`: changes of the constants in `generation_order` that give the same order, and the `kind` of stable sorts.

Two groups of survivors are not equivalent.

- `writers/merlin.py`: capital letters in the file extensions of `remove_stale_files`. These mutants survive only on a case-insensitive file system, such as the default one of macOS, which removes the same file. A case-sensitive file system, such as the usual one of Linux, leaves the stale file in place, so the mutants change the behavior there.
- `io/genotypes/vcf.py`: the 261 survivors are gaps in the selected tests. Most change the texts of error messages (`ref_mismatch_message`, `require_reference_alleles`, `check_ref_mismatch`) or are in `warn_if_index_older`, and no selected test reads those texts in full. 25 are in `peek_vcfs` and `is_stream`, which only the tests of the command line run.

## Running the tests

```sh
uv run pytest                        # tests that need the Perl outputs or MERLIN are skipped
uv run scripts/fetch_data.py         # public test data, about 370 MB
uv run scripts/oracle.py build       # the Perl and MERLIN container, needs podman with 8 GB of memory
uv run scripts/oracle.py run         # the Perl outputs
uv run scripts/oracle.py lod         # MERLIN on the r997 and port outputs, inside the container
bash scripts/build_merlin.sh ~/.local/merlin
PATH=~/.local/merlin:$PATH uv run pytest
```

Each script in `scripts/` describes its options at the top of the file. Each test for an entry in [Differences from the Perl](divergences.md) has the marker `divergence(n)`. `tests/test_divergences.py` makes sure that the page and the tests agree.

Run `uv run pytest -n 4 --dist loadgroup` for the whole suite on four worker processes, and `uv run pytest -m docs` for only the tests that read a page under `docs/`. A push that changes only Markdown files outside `src/` and `tests/` runs the strict docs build and the docs tests. Any other push runs the strict docs build and the whole suite on four workers. The pre-push hook also runs the whole suite when it cannot tell which files changed, and when the pushed commit is not the checked-out commit or staged changes exist.
