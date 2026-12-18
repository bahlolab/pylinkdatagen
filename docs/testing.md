# How linkdatagen is tested

We test the tool in three ways. We compare its outputs with the Perl LINKDATAGEN, we run it on public families, and we simulate families with a known disease locus. All test data are public or synthetic.

## Comparison with the Perl

The outputs match the Perl exactly, except for the entries in [Differences from the Perl](divergences.md).

### Perl variants

We compare with release r997 (February 2016). If two SNPs are equally good, r997 chooses one in an order that changes from run to run. We therefore use `r997-tiebreak`, a copy that chooses by position and then by SNP name. `linkdatagen` uses the same rule.

### Array data

The tests compare every table, MERLIN file and PLINK file. They use the Affymetrix 6.0 test family of LINKDATAGEN and the families of Smith et al. (2011).

### Illumina FinalReports

The tests run `linkdatagen run --finalreport` on families A and T of Smith et al. (2011). The two programs use slightly different markers, because `linkdatagen` drops markers without calls and markers in the X pseudoautosomal regions. If we remove these markers from the annotation, the outputs match, except for documented differences.

### Population tests

The tests compare `--pop-het-test` and `--best-pop-test` with r997 on the same two families. The values match. Only some of the text in the tables differs.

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

## Running the tests

```sh
uv run pytest                        # tests that need the Perl outputs or MERLIN are skipped
uv run scripts/fetch_data.py         # public test data, about 370 MB
uv run scripts/oracle.py build       # the Perl container, needs podman with 8 GB of memory
uv run scripts/oracle.py run         # the Perl outputs
bash scripts/build_merlin.sh ~/.local/merlin
PATH=~/.local/merlin:$PATH uv run pytest
```

Each script in `scripts/` describes its options at the top of the file. Each test for an entry in [Differences from the Perl](divergences.md) has the marker `divergence(n)`. `tests/test_divergences.py` makes sure that the page and the tests agree.

Run `uv run pytest -n 4 --dist loadgroup` for the whole suite on four worker processes, and `uv run pytest -m docs` for only the tests that read a page under `docs/`. A push that changes only Markdown files outside `src/` and `tests/` runs the strict docs build and the docs tests. Any other push runs the strict docs build and the whole suite on four workers. The pre-push hook also runs the whole suite when it cannot tell which files changed, and when the pushed commit is not the checked-out commit or staged changes exist.
