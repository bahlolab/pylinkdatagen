# Outputs of `linkdatagen run`

This page describes every file that `linkdatagen run` writes, and every field of `run.json`. The QC and selection tables have the same names and layouts as in the Perl LINKDATAGEN.

## Layout

All files go into the directory given with `--out`. `<stem>` is the pedigree file name without its last extension, so `--ped family.ped` gives `family`. `<chr>` is a chromosome number from 1 to 22, or 23 for X.

```text
<out>/
  run.json
  pedigree.txt
  genotypeCallRateHomHetMiss.txt
  chrX_HetRatePerSample.txt
  chrX_HetRatioPerSample.txt
  chrY_CallRatePerSample.txt
  relatedness.txt                                  (not with --relatedness-check off)
  populationFit.txt
  popHetTest.txt                                   (only with --pop-het-test)
  popHetTestDetails.txt                            (only with --pop-het-test other than summary)
  bestPopTest.txt                                  (only with --best-pop-test)
  MendelErrors.txt
  MendelErrorsPerSample.txt
  MendelErrorsPerSNP.txt
  MendelErrorsPerChromosome.txt
  familySpecificMendelianErrorGenotypesWiped.txt   (only with --mendel removeGPF)
  SNP_TotalCountPerChromosome.txt
  orderedSNPs.txt
  selectedSNPs.txt
  SNP_SelectedCountPerChromosome.txt
  missingMarkers.txt
  alleleFreqs.txt                                  (only with --freq)
  merlin/                                          (when --prog includes merlin)
    README.txt
    merlin_<chr>_<stem>.{ped,dat,map,freq,in}
    genome/
      README.txt
      merlin_genome_<stem>.{ped,map,freq,in}
      merlin_autosome_<stem>.dat
      merlin_X_<stem>.dat
  morgan/                                          (when --prog includes morgan)
    input.seeds
    runmorgan.sh
    morgan_<chr>_<stem>.{par,ped,mar}
  plink/                                           (when --prog includes plink)
    plink.map
    plink.ped
    plink.frq
```

`--prog` takes a comma-separated list. The default is `merlin,plink`, which writes both directories. `--prog plink` writes only `plink/`, `--prog merlin` writes only `merlin/`, and `--prog morgan` (alone or in the list) also writes `morgan/`.

If `--relatedness-check fail` stops the run, `relatedness.txt` is the only file written.

## What to read first

After each run, read the outputs in this order:

1. The messages on the terminal. Read every warning. The last line gives the number of markers that were called, left after the Mendel checks, and selected.
2. `run.json`. In `sample_matching`, make sure that every sequenced individual is typed. Compare `markers.called` with the number of sites in the annotation. Then look at `vcf.ref_mismatch`, `vcf.unknown_build_files` and `vcf.failed_calls`.
3. `genotypeCallRateHomHetMiss.txt`. Look for a sample whose call rate or heterozygosity differs from its relatives.
4. `chrX_HetRatioPerSample.txt`. The last column is `ok` for an individual whose X heterozygosity agrees with the recorded sex.
5. `relatedness.txt`. A `Yes` in the `Flagged` column marks a pair whose genotypes disagree with the pedigree.
6. `MendelErrorsPerSample.txt`. Look for one individual with many more errors than the others.
7. `populationFit.txt`. If another population fits much better than the `--pop` population, think about changing `--pop`. Do this check on a run without `--min-maf` and `--max-maf`, because those options favour the `--pop` population.
8. `SNP_SelectedCountPerChromosome.txt`. Make sure that every chromosome has markers and that the mean heterozygosity is near 0.5 for a common-variant panel. With `--random-snp` the mean is lower, because the choice does not prefer the most heterozygous marker.
9. The MERLIN or PLINK files. Run the linkage analysis.

The [troubleshooting page](troubleshooting.md) explains what to do when one of these checks looks wrong.

## Conventions

- Tables are tab-separated text with one header line, unless the entry says otherwise.
- `FID` and `IID` are the family and individual IDs from the pedigree.
- Sex is printed as `male`, `female` or `unknown`, from the pedigree's sex column (1, 2, or anything else).
- Rates and proportions are fractions from 0 to 1, printed with four decimals. `na` means the value cannot be computed, for example for an individual without genotypes.
- Physical positions (`bp`) are 1-based positions on the annotation's build. Genetic positions (`cM`) are centimorgans from the annotation's `cm` column, on the map that `annotation.genetic_map` in `run.json` names. In the default GRCh38 annotation, the autosomes use the sex-averaged map and X uses the female map, because X recombines only in females.
- Each marker has two alleles, A and B, from the annotation's `allele_a` and `allele_b` columns. In a version-2 annotation the population frequencies are those of allele B. In the MERLIN and PLINK files allele 1 is A and allele 2 is B.
- Chromosome 23 is X. The run drops markers in the [X pseudoautosomal regions](wgs.md#known-limitation-the-x-pseudoautosomal-regions-are-dropped) before it writes any table.

## run.json

`run.json` records the settings of the run and the counts gathered at each stage. It is a JSON object with the fields below. Paths are written as given on the command line.

| Field | Type | Meaning |
| --- | --- | --- |
| `tool` | text | Program name and version, for example `linkdatagen 0.3.0`. |
| `annotation` | object | The annotation file and the provenance lines from its header. |
| `annotation.path` | text | The `--annot` file. |
| `annotation.linkdatagen_annotation` | text | Annotation format version (`2`). Absent in a `--finalreport` run with an original Illumina annotation, which is not a version-2 file. |
| `annotation.format` | text | Present only in a `--finalreport` run with an original Illumina annotation: `illumina_legacy`, the original LINKDATAGEN Illumina layout. |
| `annotation.build` | text | Genome build of the annotation, for example `GRCh38`. It is always `GRCh37` for an original Illumina annotation. |
| `annotation.panel` | text | Description of the marker panel. |
| `annotation.panel_filter` | text | Filters applied against the full panel when the annotation was built. Present only when the annotation records them. |
| `annotation.source` | text | The legacy file that `linkdatagen annot convert-legacy` converted. Present only when the annotation records it. |
| `annotation.source_sha256` | text | SHA-256 of that legacy file. Present only when the annotation records it. |
| `annotation.non_rs_dropped` | text | Number of rows `linkdatagen annot convert-legacy` left out because their ID is not an rs-like name. Present only when the annotation records it. |
| `annotation.manifest` | text | The Illumina manifest file names (comma-separated) that `linkdatagen annot from-manifest` built the annotation from. Present only when the annotation records it. |
| `annotation.manifest_sha256` | text | SHA-256 of each of those manifests, comma-separated in the same order. Present only when the annotation records it. |
| `annotation.ambiguous` | text | `dropped` or `kept`: whether `linkdatagen annot convert-legacy` left out strand-ambiguous A/T and C/G SNPs. Present only when the annotation records it. |
| `annotation.genetic_map` | text | Description of the genetic map. |
| `annotation.frequencies` | text | Source of the allele frequencies, and which allele they are for (`allele=B`). |
| `annotation.populations` | text | Comma-separated populations with frequencies in the annotation. |
| `annotation.created` | text | Build date and the tool that built the annotation. |
| `population` | text | The `--pop` population used for allele frequencies and marker selection. |
| `min_maf` | number or null | `--min-maf`, or `null` when not given. |
| `max_maf` | number or null | `--max-maf`, or `null` when not given. |
| `input_type` | text | The kind of genotype file read: `VCF` or `FinalReport`. |
| `vcfs` | list of text | The `--vcf` files, in the order given. A file given twice is listed once. Empty in a `--finalreport` run. |
| `final_reports` | list of text | The FinalReport files that `--finalreport` found, sorted by name. Empty in a `--vcf` run. |
| `duplicate_vcfs` | list of text | `--vcf` paths that name a file already given, for example through a link. The run reads each file once and prints a warning for each repeat. |
| `samples` | list of text | VCF sample names, or FinalReport `Sample ID` values, of the genotyped pedigree individuals, in pedigree order. |
| `filters` | object | The call filters. `null` in a `--finalreport` run, which has none. |
| `filters.min_dp` | integer | `--min-dp`: lowest `FORMAT/DP` of a usable call. |
| `filters.min_gq` | integer | `--min-gq`: lowest `FORMAT/GQ` of a usable call. |
| `filters.pass_only` | true or false | True unless `--keep-filtered` was given. When true, only records with FILTER `PASS`, `.` or `RefCall` are used. |
| `filters.max_ref_mismatch` | number | `--max-ref-mismatch`: the largest fraction of compared records whose REF base can differ from the annotation before the run stops. The default is 0.01. |
| `absent_as_ref` | true or false | Whether `--absent-as-ref` was given. |
| `absent_window` | integer, bp | Left out of a `--finalreport` run. `--absent-window`. Used only with `--absent-as-ref` and only for samples without a callable BED. |
| `callable` | object | With `--absent-as-ref`, the callable BED used for each VCF sample, keyed by sample name. Empty otherwise. |
| `vcf` | object | Counts gathered while reading the VCFs, described below. `null` in a `--finalreport` run. |
| `vcf.records` | integer | Records read, on annotation chromosomes when the file is indexed, otherwise all records. |
| `vcf.failed_filter` | integer | Records at an annotation site that were not used because of their FILTER value. |
| `vcf.ref_mismatch` | integer | Records at an annotation site whose REF base differs from the annotation's. These give no call. A record of one base whose ALT is absent, `.`, `*`, `<NON_REF>` or `<*>`, as `bcftools call`, GATK `-ERC BP_RESOLUTION` and `bcftools mpileup` write at a covered site, is compared like a SNP record. Reference blocks that span more than one base are not compared. A one-base gVCF record whose REF is not a base, such as the `N` that `bcftools merge -g` writes without a FASTA, is called and not compared. |
| `vcf.ref_only_matched` | integer | One-base records with no ALT, or only a `*`, `<NON_REF>` or `<*>` ALT, at an annotation site whose REF base matched the annotation. They give homozygous reference calls and count among the records compared for `--max-ref-mismatch`. |
| `vcf.indel_records` | integer | Records at an annotation site with a REF of more than one base. These give no call at that site. |
| `vcf.other_allele_records` | integer | Records at an annotation site whose ALT alleles do not include the site's ALT allele. |
| `vcf.other_allele_calls` | integer | Calls set missing because the sample carries an allele that is neither the site's REF nor its ALT. |
| `vcf.deletion_records` | integer | Records with an allele that removes at least one annotation site downstream of the record's position. |
| `vcf.deleted_calls` | integer | Calls set missing because the sample carries such a deletion. A call that is also set missing for another allele is counted once, in this field or in `vcf.other_allele_calls`, under the record that the run read first. |
| `vcf.sites_called` | integer | Records at an annotation site that gave calls (one count per record, not per sample). |
| `vcf.block_sites` | integer | Annotation sites covered by gVCF reference blocks or all-sites reference records, summed over records. |
| `vcf.failed_calls` | integer | Calls at variant records set missing by `--min-dp` or `--min-gq`. |
| `vcf.imputed_ref` | integer | Calls filled in as homozygous reference by `--absent-as-ref`. |
| `vcf.imputed_ref_per_sample` | object | `vcf.imputed_ref` for each VCF sample, keyed by sample name. Empty without `--absent-as-ref`. |
| `vcf.uncovered_chromosomes` | list of text | Annotation chromosomes on which no VCF has a record. |
| `vcf.cohort_files` | list of text | Files used with `--absent-as-ref` that hold more than 100 samples. |
| `vcf.unknown_build_files` | list of text | Files whose `##contig` lengths match neither GRCh37 nor GRCh38, or that have no contig lengths. The run reads them, but it cannot make sure that they are on the annotation's build. |
| `finalreport` | object | Counts gathered while reading the FinalReports, described below. `null` in a `--vcf` run. |
| `finalreport.snps_in_reports` | integer | SNPs in the FinalReports, without insertions and deletions. The run counts them before it applies `--common-snps`. |
| `finalreport.absent_from_annotation` | integer | SNPs in the FinalReports that are not among the annotation markers that the run kept. The annotation can hold such a SNP, for example if it has no frequency for `--pop`. |
| `finalreport.absent_from_reports` | integer | Kept annotation markers that the FinalReports do not report. They are not used. |
| `finalreport.matched` | integer | Markers in both the FinalReports and the annotation. Markers that no sample has a call at are dropped later, and counted in `markers.called`. |
| `finalreport.unrecoded_calls` | integer | Calls set missing because their alleles are not the two alleles of the annotation SNP (a `--` call is not counted). A run warns when this is not 0. |
| `finalreport.positions_compared` | integer | SNPs compared in the file with the lowest `finalreport.position_agreement`: their position in the FinalReport against the annotation's. 0 when no file has `Chr` and `Position` columns with at least 100 comparable SNPs. |
| `finalreport.indel_snps` | integer | Annotation markers left out for every sample because one sample has an insertion or deletion call at them. SNPs that are not annotation markers are not counted. A run warns when this is not 0. |
| `finalreport.skipped_names` | integer | Distinct SNP names that the run did not read, because they are not `rs` and digits. With an annotation from `annot from-manifest`, the run also reads the marker names in that annotation. Every chip has some skipped names, so the run does not warn. |
| `finalreport.rows_read_through_alias` | integer | Markers, counted for each sample the run uses, whose call came from a row under an alias name in the `aliases` column of the annotation: the sample has no row under the kept name, or that row is a no-call and an alias row has a real call. A marker with several alias rows counts once. 0 for an annotation without aliases. |
| `finalreport.alias_rows_with_kept_name` | integer | Markers, counted for each sample, that the sample reports under the kept name and also under at least one alias. The call under the kept name stays, unless it is a no-call and an alias row has a real call. |
| `finalreport.alias_conflicts` | integer | Markers, counted for each sample, where two real calls under different names of the marker differ (a no-call is not a conflict). The genotype of that marker for that sample is set missing. |
| `finalreport.repeated_samples` | object | Samples that several files hold and no pedigree individual uses, each with its files. The run does not use those files. |
| `finalreport.duplicate_files` | list of text | `--finalreport` paths that name a file already found, for example through a link. The run reads each file once and prints a warning for each repeat. |
| `finalreport.position_agreement` | number or null | The lowest share, over the files, of compared SNPs at the annotation's position. A low share only means that a file is on another build, and the run warns. `null` when nothing was compared. |
| `markers` | object | Markers left at each stage. |
| `markers.pseudoautosomal_dropped` | integer | Annotation markers dropped because they lie in an X pseudoautosomal region. With `--vcf` the count is taken before `--min-maf` and `--max-maf` act; with `--finalreport` it is taken after them, because the annotation reader applies them. |
| `markers.called` | integer | Annotation markers with a call in at least one sample. Markers no one was called at are dropped here. |
| `markers.after_mendel` | integer | Markers left after the `--mendel` action. Equal to `markers.called` unless the action is `removeSNPs`. |
| `markers.after_wfhbs` | integer | Markers left after `--wfhbs` removal. Equal to `markers.after_mendel` when `--wfhbs` is `off`. |
| `markers.selected` | integer | Markers selected, at most one per bin. These are the markers in the MERLIN and PLINK files. |
| `mendel_action` | text | The `--mendel` action: `keep`, `removeSNPs` or `removeGPF`. |
| `mendel_errors` | integer | Genotype calls flagged as Mendel errors over all markers and individuals, before the action. Heterozygous calls of males on X count as errors. |
| `wfhbs` | text | The `--wfhbs` mode: `off`, `union` or `intersection`. |
| `pop_het_test` | text | The `--pop-het-test` mode: `summary`, `verbose`, `per-chr` or `per-chr-verbose`. `null` when the test was not asked for. |
| `best_pop_test` | boolean | Whether `--best-pop-test` was used. |
| `founder_frequencies` | boolean | Whether `--freq` was used. |
| `sex_specific_map` | boolean | Whether `--sex-specific-map` was used. |
| `population_test_note` | text | A warning that names the genotyped individuals with calls at less than 80% of the usable autosomal sites, or of all usable sites when the run has no autosomal site. The population tests are not reliable for them. `null` if there are none, or if you did not ask for a test. |
| `binsize` | number, cM | `--binsize`. 0 keeps every marker. |
| `min_dist` | number, cM | Smallest distance allowed between two selected markers: `--min-dist`, or by default half the bin size, at most 0.2 cM. |
| `random_snp` | boolean | Whether `--random-snp` was used. |
| `seed` | integer | The `--seed` of the random choice, 12345 by default. `null` without `--random-snp`. |
| `sex` | list of objects | The absolute sex check, one object for each genotyped individual in pedigree order. The keys are `fid`, `iid`, `recorded`, `x_calls`, `autosome_calls`, `x_het_rate`, `autosome_het_rate`, `x_het_ratio`, `inferred` and `flag`. They hold the values of [`chrX_HetRatioPerSample.txt`](#chrx_hetratiopersampletxt). `flag` is `null` for an individual who passes. |
| `x_masked` | list of objects | Genotyped individuals of unknown sex whose X calls the run set to missing, in pedigree order, each with `fid` and `iid`. Empty unless the run has X markers, an individual has sex 0 and `--sex-check` is `warn`. See [Absolute sex check](wgs.md#absolute-sex-check). |
| `sex_from_x` | boolean | Whether `--sex-from-x` was used. |
| `sex_inferred` | list of objects | Individuals of unknown sex whose sex `--sex-from-x` set from X, in pedigree order, each with `fid`, `iid`, `sex` (`male` or `female`) and `x_het_ratio`. Empty unless the option is used and some individual has a clear ratio. |
| `merlin_bits` | object | The size of each family as MERLIN counts it, 2*n* − *f*, keyed by family ID. *n* is the number of non-founders, and *f* is the number of founders with a child in the family. If MERLIN output for an autosome is requested, the run warns about families above 24 bits, the default limit of MERLIN. See [Troubleshooting](troubleshooting.md#merlin-runs-out-of-memory-or-is-too-slow-on-a-large-pedigree). |
| `sample_matching` | object | How pedigree individuals matched VCF samples. |
| `sample_matching.unmatched_individuals` | list of objects | Pedigree individuals without a VCF sample, in pedigree order. Each object has `fid`, `iid` and `sample`, the VCF sample name that the run looked for. |
| `sample_matching.unused_vcf_samples` | list of text | VCF or FinalReport samples that no pedigree individual uses. A FinalReport sample that several files hold is in `finalreport.repeated_samples` instead. |
| `sample_matching.untyped_affected` | list of objects | The affected individuals among `sample_matching.unmatched_individuals`. |
| `sample_matching.families` | list of objects | One object for each family, in file order, with `family`, `members`, `typed`, `affected` and `typed_affected` (counts of individuals). |
| `population_fit` | object | How well each annotation population fits the family, as in [`populationFit.txt`](#populationfittxt). |
| `population_fit.chosen` | text | The `--pop` population. |
| `population_fit.best` | text | The population that fits best. `null` when the chosen population is left out of the comparison. |
| `population_fit.gap` | number | The best population's mean log-likelihood per genotype minus the chosen population's. 0 when the chosen population is the best. |
| `population_fit.gap_se` | number | Standard error of `population_fit.gap`. |
| `population_fit.status` | text | `ok`, or the reason that the fit cannot be trusted. |
| `population_fit.individuals` | list of text | The fitted individuals, as `FID IID`, in pedigree order. |
| `population_fit.stand_ins` | list of text | Fitted individuals who are not founders. A family without a typed founder contributes its first typed individual. |
| `population_fit.coverage` | object | For each fitted individual, keyed by `FID IID`, the fraction of usable autosomal annotation sites with a call. |
| `population_fit.markers` | integer | Markers scored. |
| `population_fit.genotypes` | integer | Called genotypes scored. |
| `population_fit.scores` | list of objects | One object for each population, best first, with `population`, `mean_log_likelihood`, `gap`, `gap_se`, `correlation` and `note`. `note` gives the reason for a population that is left out, otherwise it is `null`. |
| `relatedness` | object | The relatedness check, as in [`relatedness.txt`](#relatednesstxt). |
| `relatedness.policy` | text | `--relatedness-check`: `warn`, `fail` or `off`. |
| `relatedness.status` | text | `run`, `off`, or `not run:` and the reason that no pair could be classified. |
| `relatedness.markers` | integer | Markers used by the check. |
| `relatedness.span_cm` | integer, cM | Autosomal genetic length covered by those markers, counted in 5 cM bins. |
| `relatedness.pairs` | integer | Pairs of genotyped individuals compared. |
| `relatedness.flagged` | list of objects | The flagged pairs. Each object has the columns of `relatedness.txt` except `Flagged`, with lowercase keys: `fid1`, `iid1`, `fid2`, `iid2`, `expected_kinship`, `expected_king`, `expected`, `observed_kinship`, `ibs0`, `markers`, `span_cm` and `observed`. |
| `relatedness.cross_family` | list of objects | Pairs in different families who look related but are not flagged, with the same keys as `relatedness.flagged`. |
| `relatedness.no_heterozygous` | list of text | Individuals, as `FID IID`, with no heterozygous call at the markers used. The check cannot estimate their relatedness. |

## QC tables

These tables describe the individuals and the genotype calls. `familySpecificMendelianErrorGenotypesWiped.txt` is written only with `--mendel removeGPF`, and `relatedness.txt` is not written with `--relatedness-check off`. The run writes the other tables every time.

### `pedigree.txt`

The pedigree as read, one row per individual, in file order.

| Column | Meaning |
| --- | --- |
| `FID`, `IID` | Family and individual ID. |
| `PID`, `MID` | Father's and mother's IID, or 0 for a founder. |
| `Sex` | Sex code as in the pedigree file. |
| `AffStat` | Affection code as in the pedigree file. |
| `Genotyped?` | `Yes` when the individual matched a VCF sample, otherwise `No`. |

Check this column first when an individual you expected to be typed is missing from the analysis.

### `genotypeCallRateHomHetMiss.txt`

Call rates of each genotyped individual, in pedigree order. The denominator is the number of called markers (`markers.called`): annotation markers at which at least one family member has a call. The rates are computed before the Mendel checks.

| Column | Meaning |
| --- | --- |
| `FID`, `IID` | Individual. |
| `CalRate` | Fraction of called markers at which this individual has a call. |
| `Hom` | Fraction of called markers at which this individual is homozygous. |
| `Het` | Fraction of called markers at which this individual is heterozygous. |
| `Miss` | Fraction of called markers at which this individual has no call. `CalRate` is 1 minus `Miss`. |

The rates use the calls as read, before heterozygous male X calls are set missing. A haploid call (`GT` of `0` or `1`) counts as homozygous. A male called diploid on X has his heterozygous X calls counted in `Het`, so X calling artefacts raise his `Het`.

### `chrX_HetRatePerSample.txt`

The sex check, one row per pedigree individual.

| Column | Meaning |
| --- | --- |
| `FID`, `IID` | Individual. |
| `Sex` | Recorded sex. |
| `ProHetX` | Fraction of this individual's called X markers that are heterozygous. `na` without genotypes or X calls. |
| `Sex_Specific_z-Stat` | (`ProHetX` − *m*) / √(*m*(1 − *m*)/*n*), where *m* is the mean `ProHetX` of the *n* genotyped individuals of the same recorded sex in the run. 0 when *m* is 0. `na` for unknown sex. |

An individual with a z-score beyond ±5 fails the check, and `--sex-check` decides what happens. The z-score compares individuals of the same sex in the run, so it is 0 if there is only one. `chrX_HetRatioPerSample.txt` does not have this limit.

### `chrX_HetRatioPerSample.txt`

The absolute sex check, one row per pedigree individual. The Perl does not write this table. The check divides each individual's X heterozygosity by their autosomal heterozygosity, which removes most of the effect of the calling route. With `--min-maf` or `--max-maf`, it uses only the markers that pass the MAF filter. [Absolute sex check](wgs.md#absolute-sex-check) explains the limits.

| Column | Meaning |
| --- | --- |
| `FID`, `IID` | Individual. |
| `Sex` | Recorded sex. |
| `XCalls` | Called genotypes on X, outside the pseudoautosomal regions. |
| `AutoCalls` | Called genotypes on chromosomes 1 to 22. |
| `ProHetX` | Fraction of the X calls that are heterozygous. |
| `ProHetAuto` | Fraction of the autosomal calls that are heterozygous. |
| `HetRatioX` | `ProHetX` divided by `ProHetAuto`. |
| `InferredSex` | `male` below a ratio of 0.2, `female` above 0.4, `ambiguous` between the two. `na` when the individual has fewer than 500 X calls or fewer than 1,000 autosomal calls. |
| `Flag` | `ok`, the reason that the individual fails the check, or `not checked:` and the reason. `na` for an individual without genotypes. |

With `--sex-from-x`, an individual recorded as unknown whose ratio is clearly male or female (and who has enough calls) is given that sex before the check, so the `Sex` column and every later output show it, and the individual is not flagged or masked as unknown. The run prints one line to standard error for each change, such as `Note: --sex-from-x set the sex of F C1 to male (X heterozygosity 0.000 times autosomal)`, and run.json records it. An ambiguous ratio or too few calls leave the sex unknown, with the flag below. A recorded sex is never changed.

A genotyped individual fails when the inferred sex differs from the recorded sex, when the ratio is ambiguous, or when the recorded sex is unknown and the run has X markers. `--sex-check` applies to this check as it does to the z-score. Individuals without genotypes show `na` in every column after `Sex`. If such an individual has an unknown sex and the run has X markers, the `Flag` column says so and the run prints a warning.

### `relatedness.txt`

The relatedness check, one row for every pair of genotyped individuals, in the same family or in different families. The check compares the KING-robust kinship of each pair with the kinship that the pedigree gives. It uses at most 100,000 autosomal markers with a minor allele frequency of at least 0.05 in `--pop`, and it reads the calls before the Mendel action. With `--min-maf` or `--max-maf`, it uses only the markers that pass the MAF filter, so a narrow range can leave too few markers, and the check then reports that it did not run. [Relatedness check](wgs.md#relatedness-check) explains the method and the limits.

| Column | Meaning |
| --- | --- |
| `FID1`, `IID1`, `FID2`, `IID2` | The two individuals. |
| `ExpectedKinship` | Kinship coefficient from the pedigree. 0 for individuals in different families. |
| `ExpectedKING` | The value that KING-robust gives for that kinship. It is lower than `ExpectedKinship` for an inbred individual. |
| `Expected` | The relationship in the pedigree: `parent-offspring`, `full siblings`, or the degree of `ExpectedKinship` (`duplicate`, `first degree`, `second degree`, `third degree` or `unrelated`). |
| `ObservedKinship` | KING-robust kinship from the genotypes. |
| `IBS0` | Fraction of shared markers at which the two individuals are homozygous for different alleles. Near 0 for a parent and child. |
| `Markers` | Markers called in both individuals. |
| `SpanCM` | Autosomal cM covered by those markers, counted in 5 cM bins. |
| `Observed` | The relationship from the genotypes, with the same labels as `Expected`. `NA` when the pair shares fewer than 1,000 markers or covers less than 1,750 cM. |
| `Flagged` | `Yes` if the genotypes disagree with the pedigree, otherwise `No`. |

The run flags a pair in these cases:

- The individuals are in different families and look like duplicates.
- The pedigree gives them as parent and child, full siblings, duplicates or unrelated members of one family. The observed degree is different, and `ObservedKinship` is more than 0.03 from `ExpectedKING`. For parents, children and siblings, the run also uses `IBS0`.
- The pedigree gives them as more distant relatives, and they look like duplicates or parent and child.
- The pedigree gives them as more distant relatives, the observed degree is different, and the kinship is outside a wider margin. The margin is 0.063 for a pedigree kinship of 0.125, and 0.050 for 0.0625. It is larger if `SpanCM` is below 3,545.

Values that cannot be estimated are `NA`. `--relatedness-check` decides what a flagged pair does: `warn` (the default) prints a warning and carries on, and `fail` writes this table and then stops the run.

### `populationFit.txt`

This table shows how well each population in the annotation fits the family, with the best fit first. It uses the typed founders, or the first typed individual of a family without typed founders. It uses at most 100,000 autosomal markers after the Mendel checks. The run does not change `--pop` because of this table. [Population fit](wgs.md#population-fit) explains how to read it.

| Column | Meaning |
| --- | --- |
| `rank` | 1 for the best fit. |
| `population` | Population name from the annotation. |
| `mean_log_likelihood` | Mean log-likelihood per called genotype under Hardy-Weinberg proportions. A value closer to 0 is a better fit. |
| `gap` | The best population's `mean_log_likelihood` minus this population's. It is about twice the F<sub>ST</sub> between the family's ancestry and the population. |
| `gap_se` | Jackknife standard error of `gap`, over 100 blocks of markers. |
| `correlation` | Correlation between the fitted individuals' allele frequencies and the population's, over markers. |
| `chosen` | `yes` for the `--pop` population, otherwise `no`. |
| `status` | `ok`, or the reason that the fit cannot be trusted. For a population with frequencies at fewer than 95% of the markers, the reason that it is left out. |

Numbers have six decimals, and `NA` means that the value cannot be computed. When the status is `ok`, the run warns if the chosen population's `gap` is more than 0.02 and more than twice its `gap_se`.

### `popHetTest.txt`

The run writes this file with `--pop-het-test`, which is `-popHetTest` in r997. For each genotyped individual, a chi-square test compares the counts of AA, AB and BB genotypes with the counts that the `--pop` frequencies predict. It uses the markers with a frequency from 0.4 to 0.6. A larger value is a worse fit. Use the values to compare populations, and do not convert them to p-values.

The test uses the genotypes before the Mendel checks, and it does not change them. [Differences from the Perl](divergences.md) lists where the population tests differ from r997.

| Column | Meaning |
| --- | --- |
| `Family`, `Member` | The individual's `FID` and `IID`. |
| `Sex` | `Male`, `Female` or `Unknown`. |
| `GenomeChi^2` | The chi-square over the autosomes and X. |
| `AutosomeChi^2` | The chi-square over the autosomes. |

`NA` means that the run cannot compute the value, for example because the individual has no calls at these markers. If no called marker has a frequency from 0.4 to 0.6, the run stops.

### `popHetTestDetails.txt`

The run writes this file with `--pop-het-test verbose`, `per-chr` or `per-chr-verbose`. It gives the observed and expected genotype counts behind each chi-square. The two `per-chr` modes add a row for each chromosome. The two `verbose` modes add the missing calls and the expected counts of each individual.

### `bestPopTest.txt`

The run writes this file with `--best-pop-test`, which is `-bestPopTest` in r997. It gives the autosomal chi-square of each individual for every population in the annotation. The `BEST` column names the population with the smallest value. `N/A` means that there is no value. The test uses only markers with a frequency for `--pop`.

#### How the tests differ from `populationFit.txt`

To choose a population, use `populationFit.txt`. It uses markers of all frequencies, gives a standard error, and the run warns if the choice is poor. Use the two r997 tests if you need the r997 tables, or if you want to look at each individual. The two methods can rank populations differently.

### `chrY_CallRatePerSample.txt`

The fraction of Y markers called in each individual, with columns `FID`, `IID`, `Sex` and `ChrY_Call_Rate`. The run uses only autosomes and X, so this file is always empty.

### `MendelErrors.txt`

The markers at which at least one individual has a Mendel error, sorted by chromosome and position. The marker rows sit between two lines of `=` signs.

| Column | Meaning |
| --- | --- |
| `Chr` | Chromosome as annotated. |
| `cM` | Genetic position, two decimals. |
| `bp` | Physical position. |
| `SNP_rsID` | Marker ID from the annotation. |

A call is a Mendel error when a child and a genotyped parent are homozygous for different alleles, or when both parents are homozygous for the same allele and the child is heterozygous. A son's X call is checked against his mother only. A heterozygous X call in a male is always an error. The table lists the errors found before the `--mendel` action, so with `removeSNPs` these markers are absent from every later output.

### `MendelErrorsPerSample.txt`

Mendel errors per pedigree individual.

| Column | Meaning |
| --- | --- |
| `FID`, `IID` | Individual. |
| `ME_Freq` | Number of calls of this individual that are Mendel errors. For individuals not recorded as female, heterozygous X calls are added, as in r997. Under the default `--sex-check warn` the X calls of an individual of unknown sex are missing, so none are added (entry 38 of [Differences from the Perl](divergences.md)). |
| `ME_Rate` | `ME_Freq` divided by the individual's called genotypes on autosomes and X, in scientific notation. For a male checked on X only, divided by his X calls. |
| `Checks_Conducted` | Which checks were possible, described below. |

`Checks_Conducted` takes one of these values:

- `autosome`, or `autosome and chromosome X` for a male: the individual has at least one genotyped parent.
- `chromosome X only`: a male without genotyped parents. Only his heterozygous X calls are counted.
- `no SNPs for chromosome X available; no Mendelian error check possible`: a male without genotyped parents and without X calls.
- `no Mendelian error check; individual likely a female without parents genotyped`: a female or individual of unknown sex without genotyped parents.
- `no Mendelian error check; individual not genotyped`.

Errors are counted against the child, not the parent. A wrong father therefore shows up as errors in each of his children.

### `MendelErrorsPerSNP.txt`

How many markers have 0, 1, 2 and more individuals with a Mendel error. Columns `ME_Freq` (number of individuals with an error at the marker, from 0 to the number of pedigree rows) and `#_SNPs` (number of markers).

### `MendelErrorsPerChromosome.txt`

Markers with at least one Mendel error, per chromosome, with X as 23. Columns `Chr`, `ME_Freq` (markers with an error) and `ME_Rate` (that number divided by the called markers on the chromosome, or 0 when there are none).

### `familySpecificMendelianErrorGenotypesWiped.txt`

Written only with `--mendel removeGPF`. One row for each family and marker at which a member of the family has a Mendel error. Every genotyped member of that family is set missing at that marker; other families keep their calls.

| Column | Meaning |
| --- | --- |
| `Family` | FID. |
| `Chr` | Chromosome as annotated. |
| `PhyPos` | Physical position. |
| `SNP_ID` | Marker ID. |

## Selection tables

Marker selection sorts the markers left after the Mendel and `--wfhbs` steps by chromosome and position. It then walks each chromosome in bins of `--binsize` cM. With `--random-snp` it picks a random marker instead, drawn with Perl's `rand`, seeded by `--seed` (default 12345), among the same candidates. Otherwise, in each bin it picks the marker with the highest expected heterozygosity, 2*p*(1 − *p*) from the `--pop` frequency, among those at least `min_dist` cM from the previous selected marker. Ties go to the marker with the lower position, then the lower ID.

The default spacing leaves little linkage disequilibrium between adjacent selected markers. For a family from an admixed or founder population, such as AMR or FIN, use `--min-dist 0.3`. The [measurement](testing.md#linkage-disequilibrium-between-selected-markers) gives the numbers.

### `SNP_TotalCountPerChromosome.txt`

Markers available for selection on each included chromosome: 1 to 23, or with `--regions` only the chromosomes named. Columns `Chr` and `#_SNPs`.

### `orderedSNPs.txt`

Every marker available for selection, in order. Each chromosome's markers are followed by three lines: a line of dashes, the number of markers, and another line of dashes. Each marker line ends with a tab.

| Column | Meaning |
| --- | --- |
| `Chr` | Chromosome number, 23 for X. |
| `SNP` | Marker ID. |
| `Chr(annot)` | Chromosome as annotated. |
| `Allele` | Allele A. |
| `Pos(cM)` | Genetic position as written in the annotation. |
| `Allele freq` | Frequency of allele B in `--pop`, as written in the annotation. |
| `Het` | Expected heterozygosity, 2*p*(1 − *p*). |
| `rs` | rsID from the annotation, or `NA`. |
| `bppos` | Physical position. |

### `selectedSNPs.txt`

The IDs of the selected markers, one per line, in selection order (by chromosome, then position). There is no header.

### `SNP_SelectedCountPerChromosome.txt`

Selected markers per chromosome. Columns `Chr`, `#_SNPs` and `Average_Heterozygosity` (mean expected heterozygosity of the selected markers, or `na` when there are none). It is lower with `--random-snp`, which does not prefer the most heterozygous marker.

### `missingMarkers.txt`

A log of the bin walk. It is not a regular table. The header line is `Chromosome` and `Interval`, separated by a tab. After it, the file has these kinds of lines for each chromosome:

- `chr<N> bin (<a>,<b>)` for each bin that holds at least one marker. The label is shifted by one bin: the candidates come from the interval one bin width before the one printed, so `(0.3,0.6)` is the bin from 0 to 0.3 cM.
- After such a line, `There is no marker in this bin with distance from previous SNP greater than or equal to <d> cM.` when no candidate is far enough from the previous selected marker. No marker is selected from that bin.
- For a bin with no markers at all, only the chromosome number, with no line break. The number therefore runs into the start of the next line, for example `1chr1 bin (12.3,12.6)` or `1# of Snps chosen...`. This follows the Perl and is listed as entry 7 in [Differences from the Perl](divergences.md).
- At the end of each chromosome, the number of markers chosen and their mean heterozygosity, then a blank line.

With `--random-snp` the file has another layout, which is r997's and which the oracle scenario `illumina_famT_610_randomsnp_exact` checks byte for byte. A bin that holds markers gets no line, so a bin from which no marker could be chosen is not listed. A bin with no markers at all gets `<N>No snp in interval (<a>,<b>)`, where `<N>` is the chromosome number, with the same one-bin shift of the label. The closing two lines and the blank line of each chromosome are as above.

With `--binsize 0` the file holds only the header. See [gaps in `missingMarkers.txt`](troubleshooting.md#gaps-in-missingmarkerstxt) for how to read it.

### `alleleFreqs.txt`

The run writes this file with `--freq`. It compares the panel frequency of each marker with the frequency in the genotyped founders. It lists the markers that are left before selection, in the order of `orderedSNPs.txt`. A male founder counts once on X, and other founders count twice. The run counts heterozygous X calls of males as missing. An estimate from a few founders is rough. Both frequencies are for allele 1 (A), so the panel value is one minus the value in a version-2 annotation.

| Column | Meaning |
| --- | --- |
| `Chr` | Chromosome number, 23 for X. |
| `SNP` | Marker ID. |
| `bp` | Physical position. |
| `cM` | Genetic position as written in the annotation. |
| `popAlleleFreq` | Frequency of allele 1 in `--pop`, with three decimals. |
| `fndrsAlleleFreq` | Frequency of allele 1 among the founders' observed alleles, with four decimals, or `NA` when none was observed. |
| `cntAllele1` | Observations of allele 1. A heterozygous call adds one here. |
| `cntHets` | Heterozygous founder calls, not counting males on X. |
| `cntAllele2` | Observations of allele 2. |
| `cntMiss` | Missing observations. |
| `popHetero` | Expected heterozygosity from the `--pop` frequency, 2*p*(1 − *p*), with six decimals. |

## MERLIN files

When `--prog` includes `merlin`, as it does by default, the run writes a `merlin/` directory with one set of files per chromosome and a `genome/` directory with one set for the whole genome. Chromosome X is analysed with MINX, the X-chromosome version of MERLIN.

In every file, a missing call is written as `0/0`. Allele 1 is A and allele 2 is B, so a call `1/2` is heterozygous.

### Per-chromosome files: `merlin/merlin_<chr>_<stem>.*`

One set for each chromosome that has a selected marker. With `--regions`, only the chromosomes named. A chromosome with no selected marker gets no files, and the run removes the input files (`.ped`, `.dat`, `.map`, `.freq` and `.in`) that an earlier run left in the folder for any asked chromosome that it does not write. It removes these five files also when a MERLIN script has replaced the `.ped` and `.dat` with wiped versions. It leaves the other MERLIN outputs there (`.out`, `.err`, tables and `wipe_*` folders). The files go only for the chromosomes that the run is asked for: those named by `--regions`, or 1 to 22 and X without it. A run for one chromosome therefore leaves the files of the others in a shared folder. The run prints one warning that names the chromosomes left out. With `--regions` it names every chromosome that the regions name and that has no selected marker. Without `--regions` it names every chromosome that had markers before selection and has none selected.

| File | Contents |
| --- | --- |
| `merlin_<chr>_<stem>.ped` | One line per pedigree individual, ungenotyped ones included: FID, IID, father, mother, sex, then one call per marker, then the affection status last. Tab-separated. |
| `merlin_<chr>_<stem>.dat` | One `M <marker>` line per marker, then `A disease` for the affection status. |
| `merlin_<chr>_<stem>.map` | Header `CHROMOSOME MARKER POSITION`, then one line per marker: chromosome as annotated, marker ID, and genetic position in cM with four decimals. When two neighbouring markers share a position, a four-digit counter is appended to the second and later ones (`12.34560001`), so that every position is distinct. With `--sex-specific-map`, the header is `CHROMOSOME MARKER_NAME SEX_AVERAGED_POS FEMALE_POS MALE_POS` and each line has two more fields: the female and the male position in cM with four decimals, from the annotation's `cm_female` and `cm_male` columns. The averaged position is still `cm`. Each of the three columns gets the same counter for equal neighbours, because MERLIN reads equal neighbouring positions as no recombination and skips a family that needs one. Female and male positions must not decrease along a chromosome. On X, the female field is `cm_female` when every selected X marker has one, and otherwise `cm` for the whole of X (the two maps are never mixed), and the male field repeats it, because the paternal deCODE map has no X and MINX reads only the female column on X. Female and male positions on X must not decrease either. |
| `merlin_<chr>_<stem>.freq` | For each marker, an `M <marker>` line and an `F <p1> <p2>` line with the frequencies of alleles 1 and 2 in `--pop`, each plus 0.001 and printed with three decimals. The 0.001 keeps a monomorphic allele usable. MERLIN rescales the pair to sum to 1 and prints a line such as `Locus 1:1100000:A:G frequencies sum to 1.002000, adjusted to 1.0` for each marker. |
| `merlin_<chr>_<stem>.in` | A shell script. It runs `merlin` (or `minx` for chromosome 23) with `--error`, removes the unlikely genotypes with `pedwipe`, then runs the parametric analysis with `--model param.tbl`, writing `merlin_<chr>_<stem>.out`. |

### Whole-genome files: `merlin/genome/`

| File | Contents |
| --- | --- |
| `merlin_genome_<stem>.ped` | One pedigree for all chromosomes. The six pedigree columns, affection status included, come first, then the calls of every chromosome in order. |
| `merlin_genome_<stem>.map` | The map of every chromosome, with one header line. With `--sex-specific-map`, it has the five columns of the chromosome files. |
| `merlin_genome_<stem>.freq` | The frequencies of every marker. |
| `merlin_autosome_<stem>.dat` | `A Disease`, then the autosomal markers as `M` and the X markers as `S2` (skipped), for MERLIN. |
| `merlin_X_<stem>.dat` | `A Disease`, then the X markers as `M` and the autosomal markers as `S2`, for MINX. |
| `merlin_genome_<stem>.in` | A shell script that runs the error check and `pedwipe` with MERLIN on the autosomes and MINX on X, then both analyses. A half with no marker (for example X, when no X marker is selected) is left out, because MERLIN and MINX stop on a data file with no marker. The wiped files go to `merlin_autosome_wiped_<stem>.{ped,dat}` and `merlin_X_wiped_<stem>.{ped,dat}`, and the analyses read them. The script writes `merlin_autosome_<stem>.out` and `merlin_X_<stem>.out`. |

### The run scripts and `param.tbl`

The `.in` scripts need a file called `param.tbl` in the directory where they run. It holds the disease model, one model per line, for example:

```text
Disease	0.001	0.0001,1.0,1.0	Rare_dominant
Disease	0.001	0.0001,0.0001,1.0	Rare_recessive
```

The fields are the trait name, the disease allele frequency, the penetrances for 0, 1 and 2 copies of the disease allele, and a label. The trait is called `disease` in the per-chromosome `.dat` files and `Disease` in the genome files. MERLIN matches trait names without regard to case, so one `param.tbl` with `Disease` works for both.

MERLIN reads a `param.tbl` in its working folder even without `--model`, and pedwipe always writes `wiped.dat`, `wiped.ped` and `wiped.freq`. So each script first stops if `param.tbl` is missing, before it changes any file. It then runs its error check and pedwipe in a folder of its own, named `wipe_` followed by the script's file prefix (`wipe_merlin_1_<stem>` for chromosome 1, `wipe_merlin_genome_<stem>` for the genome script). There is no `param.tbl` in that folder. The script moves the wiped files out and removes the folder before the analysis. A script never moves `param.tbl`, and scripts for different chromosomes can run at the same time in one folder. If a script stops during the error check, for example because MERLIN fails or the disk is full, the `wipe_...` folder stays behind. The next run of the same script removes it first, and you can delete it by hand. Each script still replaces its own files.

The scripts run `merlin`, `minx` and `pedwipe` from inside the `wipe_...` folder, so the folder that holds these programs must be on your `PATH` by its full name, not through `.` or a relative name such as `../merlin`. Otherwise the error check stops with `command not found` (see [troubleshooting](troubleshooting.md#the-error-check-of-a-merlin-script-stops-with-command-not-found)). The generated READMEs say so.

The scripts use only commands that sh, bash, zsh, csh and tcsh accept: `ls`, `rm`, `mkdir`, `mv`, and a subshell that changes folder. The first line of each script is `ls param.tbl > /dev/null`. If the file is missing, `ls` prints its own message, which names `param.tbl`, and fails. Run a script as `bash -e merlin_<chr>_<stem>.in` (`tcsh -f -e` for tcsh, because without `-f` tcsh reads `~/.tcshrc`, where an alias such as `rm -i` or a failing line would break the script). With `-e`, the script stops at that failure, and at any later command that fails, before it changes a file. If you paste the lines into a shell instead, or run the script without `-e`, the message is printed but the later lines still run, so check the output of every line. The generated README says the same. Because the scripts name files and folders without quoting, `linkdatagen run` with MERLIN output accepts only a pedigree file stem of unaccented (ASCII) letters, digits, `.`, `_` and `-`. A run with `--prog plink` accepts any name.

The two kinds of script treat the wiped genotypes differently:

- A per-chromosome script replaces its `.ped` and `.dat` files with the wiped versions. Run it only once per directory. If you run it again, it does the error check on genotypes that are already wiped.
- The genome script writes the wiped genotypes to new `merlin_autosome_wiped_<stem>` and `merlin_X_wiped_<stem>` files. `merlin_genome_<stem>.ped` keeps the calls as the run wrote them.

pedwipe moves the affection status after the markers, and it drops the `S2` (skipped) markers from the genome `.dat` files. MERLIN reads both changes correctly. To try several models, put them on separate lines of one `param.tbl`, instead of running a script again.

The analysis step passes `--smallswap --megabytes:9999 --founders --grid 0.3 --pairs --ibd --extended --best --exp --model param.tbl --pdf --tabulate`. Edit the script to change them.

### `README.txt`

`merlin/README.txt` and `merlin/genome/README.txt` explain the files and `param.tbl` for someone who opens the directory without this page. They keep the text of the Perl LINKDATAGEN.

## PLINK files

When `--prog` includes `plink`, as it does by default, the run writes the PLINK 1 text format to `plink/`. Fields are separated by spaces and each line ends with a space. PLINK 1.9 and PLINK 2 read `plink.ped` and `plink.map` as written. Load them with `plink --file plink/plink` in PLINK 1.9 and with `plink2 --pedmap plink/plink` in PLINK 2, which rejects `--file`.

| File | Contents |
| --- | --- |
| `plink.map` | One line per selected marker: chromosome number (23 for X), marker rsID or ID, genetic position in cM with two decimals, and physical position. |
| `plink.ped` | One line per genotyped individual (ungenotyped individuals are left out): the six pedigree columns, then two alleles per marker, `1` for A and `2` for B. A missing call is `0 0`. |
| `plink.frq` | The panel frequencies of the selected markers, in the layout of PLINK 1.9 `--freq`: the header `CHR SNP A1 A2 MAF NCHROBS`, then one line per marker of `plink.map`, in the same order. `A1` is `1` and `A2` is `2`, the allele codes of `plink.ped`. `MAF` is the `--pop` frequency of allele 1 (A), which can be above 0.5, so it is one minus the annotation's frequency for a version-2 annotation. `NCHROBS` is 0, because the panel's sample size is not recorded. |

`plink.frq` is for programs that need population frequencies. Without it, they estimate the frequencies from the few individuals in the family. In PLINK 1.9, add `--read-freq plink/plink.frq`.

plink2 skips a frequency if the family does not show both alleles of the marker. To prevent this, first write a file set that has both alleles for every marker:

```sh
plink2 --pedmap plink/plink --make-pgen --out plink/alleles \
  --ref-allele force plink/plink.frq 3 2 --alt1-allele force plink/plink.frq 4 2
plink2 --pfile plink/alleles --read-freq plink/plink.frq
```

The first command warns twice about a missing variant ID, because it reads the header of `plink.frq` as a marker. You can ignore these warnings. Add your analysis options to the second command.

## MORGAN files

When `--prog` includes `morgan`, the run writes the input of MORGAN's `lm_markers` program to `morgan/`, in the format of r997. The files use the `lm_markers` program and the parameter statements of MORGAN 2.9, as r997 wrote them. MORGAN 3 replaced `lm_markers` by `lm_linkage` with other statements, so these files do not run in it unchanged. MORGAN is useful for pedigrees that are too large for MERLIN. The files hold one affected-status trait that the program scans over every interval between adjacent markers. The files are:

| File | Content |
| --- | --- |
| `input.seeds` | Three lines with the seeds of MORGAN's sampler, the same in every run. |
| `runmorgan.sh` | One `lm_markers morgan_<chr>_<stem>.par` line for each chromosome. |
| `morgan_<chr>_<stem>.par` | The settings of one chromosome: the file names (with `morgan_<chr>_<stem>.oped`, where MORGAN writes the pedigree in its own order if the file lists a child before a parent, and replaces it on a later run, entry 73), the pedigree size, the trait penetrances and allele frequencies, and the Monte Carlo and burn-in iterations. |
| `morgan_<chr>_<stem>.ped` | Every pedigree individual, genotyped or not, as individual, father, mother, sex and affection, without genotypes. |
| `morgan_<chr>_<stem>.mar` | The marker positions in cM, the allele frequencies of the selected markers, and the calls (`1 1`, `1 2`, `2 2`, or `0 0` for missing) of each genotyped individual after its name. |

Chromosome X is 23. A chromosome with no selected marker gets no files. The X files have the same form as an autosome's, so MORGAN reads a male as a homozygote. The tool gives no valid X-linked analysis with MORGAN. Use MERLIN (MINX) for X. The frequencies are those of the `--pop` population, with allele 1 (A) first. They print with four decimals, kept between 0.0001 and 0.9999. r997 prints two decimals, so a rare allele reads 0.00 (entry 6 in [Differences from the Perl](divergences.md)). The positions and the calls of an individual go on to the next line after 1,000 characters, because MORGAN 2.9 stops on a line of more than 2,000 characters (entry 72).

MORGAN 2.9 reads at most 500 markers on a chromosome. If more are selected, the run prints a warning that names the chromosomes and still writes the files. Select fewer markers with a larger `--binsize`, or build MORGAN with larger `MAX_MARK` and `MAX_LOC` values in its `Headers/limdefs.h`.

The settings of the `.par` files have the values of r997 unless you change them: `--morgan-penetrances` (default 0.05, 0.9 and 0.9 for the three genotypes), `--morgan-disease-freqs` (0.9999 and 0.0001), `--morgan-iterations` (30000) and `--morgan-burn-in` (1000). Give lists with commas, for example `--morgan-penetrances 0.01,0.8,0.8`. Run the analysis from inside `morgan/` with `bash runmorgan.sh`, once MORGAN 2.9 is installed.

MORGAN keeps only the first 15 characters of a name, and it cannot read a name with a single or double quote, a hash mark or a comma. A MORGAN run stops, before it reads the annotation or the genotypes, if an individual ID has one of these characters, if two IDs share their first 15 characters, or if one ID is in two families (the files name individuals without a family). A longer ID is accepted when it stays unique after the cut. Rename the individuals in the pedigree file.
