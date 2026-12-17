# Gene-drop simulation

The other checks in `docs/testing.md` use real families with a known answer. They show that a true locus is found in those families. They do not measure how often the pipeline excludes a true locus, or reports a locus where there is none, once genotypes carry errors and missing calls and the model is only partly right. `scripts/gene_drop.py` measures that without the Perl. It drops founder haplotypes from a phased panel through a pedigree, writes the members' genotypes as a VCF, runs `linkdatagen run` and the MERLIN scripts that it writes, and counts. The code is in `scripts/gene_drop.py` (the steps), `scripts/gene_drop_sim.py` (pedigrees, inheritance, errors and VCF) and `scripts/gene_drop_report.py` (the report). `scripts/annotation/gene_drop.sbatch` runs it as Slurm arrays. All seeds come from the scenario name, the replicate and the chromosome, so a rerun gives the same numbers.

## What it simulates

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

## Running it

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

## What it reports and when it passes

`report/report.md` and `report/summary.tsv` give, for each alternative scenario and each analysis, the median LOD at the true locus, the share of readable replicates with a LOD below -2 there (false exclusion; replicates with no grid point near the locus are shown as `unread` and left out of its denominator), power at LOD 1.5 and 3 (the share of all replicates that exceed it, so an unread replicate counts as not reaching it), and the null rates from `merlin --simulate`. For each null family they give the share of replicates whose genome-wide maximum LOD exceeds 3 and exceeds 1.5. For the fault scenario they give how many replicates each check caught. Rates come with the upper end of a 95 percent Wilson interval.

The run passes when, for the true model, false exclusion is under 1 percent in every alternative scenario; when the genome-wide maximum LOD is above 3 in under 5 percent of the null replicates of each family, for the true and the fully penetrant model; and when every planted swap and sex error is caught by the relatedness or sex check, the Mendel counts or MERLIN's error check. The report says INCOMPLETE, and exits non-zero, when any planned scenario, null family or fault design has fewer finished units than planned, and it shows planned and finished counts for each. The verdict uses point estimates, as the issue does. With 200 replicates and no events the Wilson upper bound is near 2 percent, so a pass says that the rate is not above the target in this sample, not that it is proved below it.

A family of this size has a low LOD ceiling. A fully informative, fully penetrant dominant pedigree such as `dom3g` reaches about 2, and the nuclear family about 1, so a LOD above 3 is unlikely under any model. The null criterion is therefore easy to meet for these families, and the 1.5 column and the power columns carry more information.

## Cost

The first three families are cheap and their figures are estimates from the run times of the whole-genome family runs, not measurements. An alternative unit takes about 10 minutes on one CPU, including 25 `merlin --simulate` reruns, a null unit about 3.5 minutes on an average chromosome, and a fault unit about 20 minutes. The `dom4g` family is the expensive one, because MERLIN's time grows about two-fold per bit and it has 22 bits against 14 for `dom3g`. One replicate on a synthetic 110 cM chromosome (366 markers, MERLIN 1.1.2 on one core of a laptop) took 9 minutes: about 2 minutes for the `--error` and `pedwipe` steps and 7 minutes (415 seconds, 2.0 GB at peak) for the analysis the script runs, against about 20 seconds in all for `dom3g`. One `merlin --simulate` rerun took 4.3 minutes, so 25 reruns would take nearly two hours on that chromosome, and the simulation is switched off for `dom4g`. Time scales with the number of markers, so an average autosome of about 160 cM takes about 13 minutes and a whole-genome null replicate of 23 chromosomes about 5 hours. The default plan has 12,230 units: 2,200 alternative, 6,900 null and 30 fault units for the first three families (about 780 CPU hours), and 800 alternative and 2,300 null units for `dom4g` (about 175 and 500 CPU hours). The total is about 1,450 CPU hours. Most of the `dom4g` cost is its null replicates, which `REPS=null_dom4g=40` cuts to about 200 CPU hours (total about 1,150). A task needs 16 GB (a run on chromosome 1 is the largest), and a bundle of 14 units takes up to a few hours, so the script asks for 8 hours. `prepare` reads the panel once per chromosome and needs 24 GB and under 4 hours. `RERUNS` and the replicate counts change the total.
