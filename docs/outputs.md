# Outputs of `linkdatagen run`

This page lists every file that `linkdatagen run` writes, with its columns and units, and every field of `run.json`. It describes the current release. The QC and selection tables keep the names and layouts of the Perl LINKDATAGEN, so scripts written for those tables still work.

## Layout

All files go into the directory given with `--out`. `<stem>` is the pedigree file name without its last extension, so `--ped family.ped` gives `family`. `<chr>` is a chromosome number from 1 to 22, or 23 for X.

```text
<out>/
  run.json
  pedigree.txt
  genotypeCallRateHomHetMiss.txt
  chrX_HetRatePerSample.txt
  chrY_CallRatePerSample.txt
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
  merlin/                                          (with --prog merlin, the default)
    README.txt
    merlin_<chr>_<stem>.{ped,dat,map,freq,in}
    genome/
      README.txt
      merlin_genome_<stem>.{ped,map,freq,in}
      merlin_autosome_<stem>.dat
      merlin_X_<stem>.dat
  plink/                                           (with --prog plink, the default)
    plink.map
    plink.ped
```

## What to read first

Read the outputs in this order after every run. Each step tells you whether the next one is worth reading.

1. **The messages on the terminal.** The last line gives the markers called, the markers left after the Mendel checks and the markers selected. Warnings come before it, on standard error: chromosomes that no VCF covers, files used with `--absent-as-ref` that hold more than 100 samples, and individuals who fail the sex check.
2. **`run.json`.** Compare `markers.called` with the number of annotation sites on the chromosomes you asked for. Check `vcf.ref_mismatch`, `vcf.failed_calls` and, with `--absent-as-ref`, `vcf.imputed_ref_per_sample`.
3. **`genotypeCallRateHomHetMiss.txt`.** Look for a sample whose call rate or heterozygosity differs from its relatives.
4. **`chrX_HetRatePerSample.txt`.** Males should have an X heterozygosity near 0 and females clearly above 0.
5. **`MendelErrorsPerSample.txt`.** Look for one individual with many more errors than the others.
6. **`SNP_SelectedCountPerChromosome.txt`.** Check that every chromosome has markers and that the mean heterozygosity is near 0.5 for a common-variant panel.
7. **The MERLIN or PLINK files.** Run the linkage analysis.

The [troubleshooting page](troubleshooting.md) explains what to do when one of these checks looks wrong.

## Conventions

- Tables are tab-separated text with one header line, unless the entry says otherwise.
- `FID` and `IID` are the family and individual IDs from the pedigree.
- Sex is printed as `male`, `female` or `unknown`, from the pedigree's sex column (1, 2, or anything else).
- Rates and proportions are fractions from 0 to 1, printed with four decimals. `na` means the value cannot be computed, for example for an individual without genotypes.
- Physical positions (`bp`) are 1-based positions on the annotation's build. Genetic positions (`cM`) are sex-averaged centimorgans from the annotation's `cm` column.
- Each marker has two alleles, A and B, from the annotation's `allele_a` and `allele_b` columns. In a version-2 annotation the population frequencies are those of allele B. In the MERLIN and PLINK files allele 1 is A and allele 2 is B.
- A chromosome number of 23 means X. Markers in the X pseudoautosomal regions are dropped before any table is written (see [Differences from the Perl](divergences.md), entry 17).

## run.json

`run.json` records the settings of the run and the counts gathered at each stage. It is a JSON object with the fields below. Paths are written as given on the command line.

| Field | Type | Meaning |
| --- | --- | --- |
| `tool` | text | Program name and version, for example `linkdatagen 0.1.0`. |
| `annotation` | object | The annotation file and the provenance lines from its header. |
| `annotation.path` | text | The `--annot` file. |
| `annotation.linkdatagen_annotation` | text | Annotation format version (`2`). |
| `annotation.build` | text | Genome build of the annotation, for example `GRCh38`. |
| `annotation.panel` | text | Description of the marker panel. |
| `annotation.panel_filter` | text | Filters applied against the full panel when the annotation was built. Present only when the annotation records them. |
| `annotation.genetic_map` | text | Description of the genetic map. |
| `annotation.frequencies` | text | Source of the allele frequencies, and which allele they are for (`allele=B`). |
| `annotation.populations` | text | Comma-separated populations with frequencies in the annotation. |
| `annotation.created` | text | Build date and the tool that built the annotation. |
| `population` | text | The `--pop` population used for allele frequencies and marker selection. |
| `vcfs` | list of text | The `--vcf` files, in the order given. |
| `samples` | list of text | VCF sample names of the genotyped pedigree individuals, in pedigree order. |
| `filters` | object | The call filters. |
| `filters.min_dp` | integer | `--min-dp`: lowest `FORMAT/DP` of a usable call. |
| `filters.min_gq` | integer | `--min-gq`: lowest `FORMAT/GQ` of a usable call. |
| `filters.pass_only` | true or false | True unless `--keep-filtered` was given. When true, only records with FILTER `PASS`, `.` or `RefCall` are used. |
| `absent_as_ref` | true or false | Whether `--absent-as-ref` was given. |
| `absent_window` | integer, bp | `--absent-window`. Used only with `--absent-as-ref` and only for samples without a callable BED. |
| `callable` | object | With `--absent-as-ref`, the callable BED used for each VCF sample, keyed by sample name. Empty otherwise. |
| `vcf` | object | Counts gathered while reading the VCFs, described below. |
| `vcf.records` | integer | Records read, on annotation chromosomes when the file is indexed, otherwise all records. |
| `vcf.failed_filter` | integer | Records at an annotation site that were not used because of their FILTER value. |
| `vcf.ref_mismatch` | integer | Records at an annotation site whose REF base differs from the annotation's. These give no call. gVCF reference blocks are not compared. |
| `vcf.indel_records` | integer | Records at an annotation site with a REF of more than one base. These give no call at that site. |
| `vcf.other_allele_records` | integer | Records at an annotation site whose ALT alleles do not include the site's ALT allele. |
| `vcf.other_allele_calls` | integer | Calls set missing because the sample carries an allele that is neither the site's REF nor its ALT. |
| `vcf.deletion_records` | integer | Records with an allele that removes at least one annotation site downstream of the record's position. |
| `vcf.deleted_calls` | integer | Calls set missing because the sample carries such a deletion. A call already counted in `vcf.other_allele_calls` is not counted again. |
| `vcf.sites_called` | integer | Records at an annotation site that gave calls (one count per record, not per sample). |
| `vcf.block_sites` | integer | Annotation sites covered by gVCF reference blocks or all-sites reference records, summed over records. |
| `vcf.failed_calls` | integer | Calls at variant records set missing by `--min-dp` or `--min-gq`. |
| `vcf.imputed_ref` | integer | Calls filled in as homozygous reference by `--absent-as-ref`. |
| `vcf.imputed_ref_per_sample` | object | `vcf.imputed_ref` for each VCF sample, keyed by sample name. Empty without `--absent-as-ref`. |
| `vcf.uncovered_chromosomes` | list of text | Annotation chromosomes on which no VCF has a record. |
| `vcf.cohort_files` | list of text | Files used with `--absent-as-ref` that hold more than 100 samples. |
| `markers` | object | Markers left at each stage. |
| `markers.pseudoautosomal_dropped` | integer | Annotation markers dropped because they lie in an X pseudoautosomal region. |
| `markers.called` | integer | Annotation markers with a call in at least one sample. Markers no one was called at are dropped here. |
| `markers.after_mendel` | integer | Markers left after the `--mendel` action. Equal to `markers.called` unless the action is `removeSNPs`. |
| `markers.after_wfhbs` | integer | Markers left after `--wfhbs` removal. Equal to `markers.after_mendel` when `--wfhbs` is `off`. |
| `markers.selected` | integer | Markers selected, at most one per bin. These are the markers in the MERLIN and PLINK files. |
| `mendel_action` | text | The `--mendel` action: `keep`, `removeSNPs` or `removeGPF`. |
| `mendel_errors` | integer | Genotype calls flagged as Mendel errors over all markers and individuals, before the action. Heterozygous calls of males on X count as errors. |
| `wfhbs` | text | The `--wfhbs` mode: `off`, `union` or `intersection`. |
| `binsize` | number, cM | `--binsize`. 0 keeps every marker. |
| `min_dist` | number, cM | Smallest distance allowed between two selected markers: `--min-dist`, or by default half the bin size, at most 0.2 cM. |

## QC tables

These tables describe the individuals and the genotype calls. All of them except `familySpecificMendelianErrorGenotypesWiped.txt` are always written.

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

Male X calls count as homozygous.

### `chrX_HetRatePerSample.txt`

The sex check, one row per pedigree individual.

| Column | Meaning |
| --- | --- |
| `FID`, `IID` | Individual. |
| `Sex` | Recorded sex. |
| `ProHetX` | Fraction of this individual's called X markers that are heterozygous. `na` without genotypes or X calls. |
| `Sex_Specific_z-Stat` | (`ProHetX` − *m*) / √(*m*(1 − *m*)/*n*), where *m* is the mean `ProHetX` of the *n* genotyped individuals of the same recorded sex in the run. 0 when *m* is 0. `na` for unknown sex. |

An individual whose z-score is beyond ±5 fails the sex check. What happens then depends on `--sex-check`: `warn` (the default) prints a warning and carries on, `fail` stops the run, and `off` skips the check. Because the z-score is relative to the other individuals of the same sex in the run, it is 0 when only one individual of that sex is genotyped. Read `ProHetX` directly as well.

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
| `ME_Freq` | Number of calls of this individual that are Mendel errors. For individuals not recorded as female, heterozygous X calls are added. |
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

Marker selection sorts the markers left after the Mendel and `--wfhbs` steps by chromosome and position. It then walks each chromosome in bins of `--binsize` cM. In each bin it picks the marker with the highest expected heterozygosity, 2*p*(1 − *p*) from the `--pop` frequency, among those at least `min_dist` cM from the previous selected marker. Ties go to the marker with the lower position, then the lower ID.

### `SNP_TotalCountPerChromosome.txt`

Markers available for selection on each chromosome from 1 to 23. Columns `Chr` and `#_SNPs`.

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

Selected markers per chromosome. Columns `Chr`, `#_SNPs` and `Average_Heterozygosity` (mean expected heterozygosity of the selected markers, or `na` when there are none).

### `missingMarkers.txt`

A log of the bin walk. It is not a regular table. After the header `Chromosome Interval`, the file has these kinds of lines for each chromosome:

- `chr<N> bin (<a>,<b>)` for each bin that holds at least one marker. The label is shifted by one bin: the candidates come from the interval one bin width before the one printed, so `(0.3,0.6)` is the bin from 0 to 0.3 cM.
- After such a line, `There is no marker in this bin with distance from previous SNP greater than or equal to <d> cM.` when no candidate is far enough from the previous selected marker. No marker is selected from that bin.
- For a bin with no markers at all, only the chromosome number, with no line break. The number therefore runs into the start of the next line, for example `1chr1 bin (12.3,12.6)` or `1# of Snps chosen...`. This follows the Perl and is listed as entry 7 in [Differences from the Perl](divergences.md).
- At the end of each chromosome, the number of markers chosen and their mean heterozygosity, then a blank line.

With `--binsize 0` the file holds only the header. See [gaps in `missingMarkers.txt`](troubleshooting.md#gaps-in-missingmarkerstxt) for how to read it.

## MERLIN files

With `--prog merlin` (the default) the run writes a `merlin/` directory with one set of files per chromosome and a `genome/` directory with one set for the whole genome. Chromosome X is analysed with MINX, the X-chromosome version of MERLIN.

In every file, a missing call is written as `0/0`. Allele 1 is A and allele 2 is B, so a call `1/2` is heterozygous.

### Per-chromosome files: `merlin/merlin_<chr>_<stem>.*`

One set for each chromosome that has markers. With `--regions`, only the chromosomes named, and X whenever it is named.

| File | Contents |
| --- | --- |
| `merlin_<chr>_<stem>.ped` | One line per pedigree individual, ungenotyped ones included: FID, IID, father, mother, sex, then one call per marker, then the affection status last. Tab-separated. |
| `merlin_<chr>_<stem>.dat` | One `M <marker>` line per marker, then `A disease` for the affection status. |
| `merlin_<chr>_<stem>.map` | Header `CHROMOSOME MARKER POSITION`, then one line per marker: chromosome as annotated, marker ID, and genetic position in cM with four decimals. When two neighbouring markers share a position, a four-digit counter is appended to the second and later ones (`12.34560001`), so that every position is distinct. |
| `merlin_<chr>_<stem>.freq` | For each marker, an `M <marker>` line and an `F <p1> <p2>` line with the frequencies of alleles 1 and 2 in `--pop`, each plus 0.001 and printed with three decimals. The 0.001 keeps a monomorphic allele usable; MERLIN rescales the pair. |
| `merlin_<chr>_<stem>.in` | A shell script. It runs `merlin` (or `minx` for chromosome 23) with `--error`, removes the unlikely genotypes with `pedwipe`, then runs the parametric analysis with `--model param.tbl`, writing `merlin_<chr>_<stem>.out`. |

### Whole-genome files: `merlin/genome/`

| File | Contents |
| --- | --- |
| `merlin_genome_<stem>.ped` | One pedigree for all chromosomes. The six pedigree columns, affection status included, come first, then the calls of every chromosome in order. |
| `merlin_genome_<stem>.map` | The map of every chromosome, with one header line. |
| `merlin_genome_<stem>.freq` | The frequencies of every marker. |
| `merlin_autosome_<stem>.dat` | `A Disease`, then the autosomal markers as `M` and the X markers as `S2` (skipped), for MERLIN. |
| `merlin_X_<stem>.dat` | `A Disease`, then the X markers as `M` and the autosomal markers as `S2`, for MINX. |
| `merlin_genome_<stem>.in` | A shell script that runs the error check and `pedwipe` with MERLIN on the autosomes and MINX on X, then both analyses. It writes `merlin_autosome_<stem>.out` and `merlin_X_<stem>.out`. |

### The run scripts and `param.tbl`

The `.in` scripts need a file called `param.tbl` in the directory where they run. It holds the disease model, one model per line, for example:

```text
Disease	0.001	0.0001,1.0,1.0	Rare_dominant
Disease	0.001	0.0001,0.0001,1.0	Rare_recessive
```

The fields are the trait name, the disease allele frequency, the penetrances for 0, 1 and 2 copies of the disease allele, and a label. The scripts move `param.tbl` aside while the error check runs and put it back for the analysis. They also replace the `.ped` and `.dat` files with the wiped versions, so run each script only once per directory. To try several models, put them on separate lines of one `param.tbl` rather than running the script again.

The analysis step passes `--smallswap --megabytes:9999 --founders --grid 0.3 --pairs --ibd --extended --best --exp --model param.tbl --pdf --tabulate`. Edit the script to change them. The trait is called `disease` in the per-chromosome `.dat` files and `Disease` in the genome files, so the first field of `param.tbl` must match the files you run.

### `README.txt`

`merlin/README.txt` and `merlin/genome/README.txt` explain the files and `param.tbl` for someone who opens the directory without this page. They keep the text of the Perl LINKDATAGEN.

## PLINK files

With `--prog plink` (the default) the run writes the PLINK 1 text format to `plink/`. Fields are separated by spaces and each line ends with a space. PLINK 1.9 and PLINK 2 read the files as written; use `plink --file plink/plink` to load them.

| File | Contents |
| --- | --- |
| `plink.map` | One line per selected marker: chromosome number (23 for X), marker rsID or ID, genetic position in cM with two decimals, and physical position. |
| `plink.ped` | One line per genotyped individual (ungenotyped individuals are left out): the six pedigree columns, then two alleles per marker, `1` for A and `2` for B. A missing call is `0 0`. |
