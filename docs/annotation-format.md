# The annotation file format

This page describes the annotation file that `linkdatagen run` reads. Use it to check a release file, or to make your own. [Building the annotations](annotations.md) says how the release files are built. This page says what is in them.

An annotation (version 2) is a gzipped, tab-separated text file with three parts: header lines that start with `##`, one column line that starts with `#`, and one row for each marker. The command `linkdatagen annot build` writes one for a sequenced panel, `linkdatagen annot from-manifest` writes one for a genotyping array, and `linkdatagen annot convert-legacy` converts an original LINKDATAGEN chip file.

## An example

These are the first lines of the GRCh38 release annotation, `grch38_1kg30x_decode2019.tsv.gz`. The file has 32 population columns. Only the first three are shown here.

```text
##linkdatagen_annotation=2
##build=GRCh38
##panel=1000G_30x_biallelic_snv_maf0.05
##panel_filter=conflicts_removed; min_span_af=0.01
##genetic_map=decode2019_avg_hg38 (interpolated; X is female)
##frequencies=1000G_30x; allele=B
##populations=ALL,AFR,AMR,...
##created=2026-12-11; tool=linkdatagen 0.1.0
#chrom	pos	id	rsid	ref	alt	allele_a	allele_b	cm	cm_male	cm_female	ALL	AFR	AMR	...
1	13649	1:13649:G:C	NA	G	C	C	G	0.0	0.0	0.0	0.918176	0.978164	0.814286	...
1	13868	1:13868:A:G	NA	A	G	A	G	0.0	0.0	0.0	0.268582	0.099104	0.260204	...
```

## Header lines

A header line is `##key=value`. The reader splits it at the first `=`. The first line must be `##linkdatagen_annotation=2`. A file with another version, or none, stops the run. The reader stops when the `#` column line is missing.

The builders write these lines, in this order.

| Line | Written by | Meaning |
| --- | --- | --- |
| `##linkdatagen_annotation` | all | The format version. It is always `2`. |
| `##build` | all | The genome build of the positions: `GRCh37` or `GRCh38`. |
| `##panel` | all | The reference panel that the frequencies come from. For an array annotation it also names the manifests. For a converted legacy file it names the source file. |
| `##source` | `convert-legacy` | The name of the legacy file that was converted. |
| `##source_sha256` | `convert-legacy` | The SHA-256 checksum of that file. |
| `##ambiguous` | `convert-legacy` | `dropped` or `kept`: whether the strand-ambiguous A/T and C/G SNPs were left out. |
| `##non_rs_dropped` | `convert-legacy` | The number of source rows left out because their ID is not an rs-like name. |
| `##panel_filter` | `build` and `from-manifest`, when the panel VCFs are given | How sites were removed where the panel has other records. `conflicts_removed` means that a site was dropped if the panel has another record at the same position, or if a short deletion or a structural deletion with a frequency of at least `min_span_af` covers it. The text `phase3_deletions` is added when `--phase3-deletions` was set. |
| `##genetic_map` | all | The genetic map that gave the `cm` column. |
| `##frequencies` | all | What the population columns hold. The text ends in `allele=B`: the frequencies are for allele B. |
| `##populations` | all | The population columns, in file order, separated by commas. Each one must be a column. |
| `##created` | all | The build date and the tool, as `YYYY-MM-DD; tool=linkdatagen <version>`. If the environment variable `SOURCE_DATE_EPOCH` is set, its date is used, so that a build can be repeated byte for byte. |
| `##manifest` | `from-manifest` | The manifest file names, separated by commas. |
| `##manifest_sha256` | `from-manifest` | The SHA-256 checksum of each manifest, in the same order. |

`linkdatagen run` copies the header lines into `run.json`, under `annotation` (see [Outputs](outputs.md)). The reader does not use any line other than `linkdatagen_annotation` and `populations`. The other lines record where the file came from. The `##manifest` line has one more use: it marks an array annotation that `from-manifest` wrote, and a FinalReport run then keeps every marker name, not only the names that look like `rs123`.

## Columns

The column line starts with `#`, and the names are separated by tabs. The fixed columns come first, then the optional sex-specific maps, then one column for each population.

| Column | Required | Meaning |
| --- | --- | --- |
| `chrom` | yes | The chromosome, without a `chr` prefix: `1` to `22`, `X`, or another name. The builders write rows in the order 1 to 22, X, then others. |
| `pos` | yes | The position on the build in `##build`. Positions are 1-based, as in a VCF. |
| `id` | yes | The marker ID. A sequenced-panel annotation uses `chrom:pos:ref:alt`. An array annotation uses the name of the marker on the array. |
| `rsid` | no | The rs name of the marker, or `NA`. A panel annotation fills it when the source ID starts with `rs`. If the column is missing, the reader fills it with `NA`. |
| `ref` | yes | The reference allele at the site. |
| `alt` | yes | The alternate allele at the site. |
| `allele_a` | yes | Allele A. |
| `allele_b` | yes | Allele B. |
| `cm` | yes | The genetic position in centimorgans, from the sex-averaged map. |
| `cm_male` | no | The genetic position on the paternal map. It is `NA` where the map has no points, such as X. |
| `cm_female` | no | The genetic position on the maternal map. |
| a population name | one or more | The frequency of allele B in that population. The names are the ones in `##populations`. |

The columns `cm`, `cm_male` and `cm_female` are rounded to six decimals when a builder writes them, and so are the frequencies. The reader keeps `pos`, `cm` and the frequency of the chosen population as written, so that the tables of `linkdatagen run` print them as they appear in the file. It reads the other columns as numbers only.

### Missing values

The reader treats `NA` and an empty field as missing. The builders write `NA`. A row without a chromosome or a position stops the run. A file with no rows stops it as well.

### Alleles and frequencies

Allele A is the alphabetically smaller of `ref` and `alt`, and allele B is the larger one. A population column holds the frequency of allele B. When `alt` is allele B, this is the frequency of the alternate allele. When `ref` is allele B, the builder writes one minus the alternate allele frequency. Positions, `ref` and `alt` are on the forward strand of the build, as in the panel VCF. Genotype code `2` in the output counts two copies of allele B.

`annot build` drops every position that has more than one record in the sites table, so a position with a split multiallelic site is not in the file.

### Array annotations

An array annotation has no panel alleles: the columns `ref` and `alt` are present but `NA` in every row. Its `allele_a` and `allele_b` are the two alleles of the marker on the Top strand of the array. Such a file works with `--finalreport` only. With `--vcf`, `linkdatagen run` stops, because a VCF call cannot be matched without a reference allele. A file that has `ref` and `alt` for any row is a panel annotation, and `--finalreport` stops on it. For a FinalReport run, the reader turns the frequencies into allele A frequencies, because a FinalReport call counts allele A.

## Original LINKDATAGEN annotation files

`linkdatagen annot convert-legacy` and `linkdatagen run --finalreport` also read the files of the original Perl LINKDATAGEN. There are three kinds, and the tool tells them apart from the first lines.

- Affymetrix files (`annot*.txt`) have one header line, which the reader skips, then fixed columns in this order: probe set ID, rs name, chromosome, strand, genetic position, position, then one frequency for each population.
- Legacy Illumina files have one header line, then these columns: rs name, probe ID, chromosome, strand, genetic position, position, `SNP_type` (two alleles such as `T/G`), then one frequency for each population.
- Universal files (used for sequencing and some arrays) start with comment lines. One of them reads `# Minimum LINKDATAGEN revision: N`, and the tool stops if `N` is newer than the revision it ports. A header line then names the columns `Chrom`, `physical_position_build37`, `rs_name`, `Strand`, `TOPBOT`, `deCODE_genetic_map_position`, `A`, `B`, and the populations. A population column is named `allele_frequencies_CEU` or `CEU`.

A legacy file has the 11 populations `CEU`, `ASW`, `CHB`, `CHD`, `GIH`, `JPT`, `LWK`, `MEX`, `MKK`, `TSI` and `YRI`. The positions are on GRCh37, and frequencies are of allele A. A chromosome may start with `chr`, and the tool removes it. A chromosome of `---` is missing. A position, genetic position or frequency that is not a number is missing: the files use `NA`, `-` (Illumina genetic positions) and `---` (Affymetrix). `convert-legacy` keeps rows that have an rs-like ID, a chromosome and position, and two different alleles, and writes frequencies of allele B as one minus the source text, calculated in decimal so that no digit is lost. Its output has the header lines in the table above, with `##build=GRCh37`.

## Columns that the reader ignores

The reader ignores the columns `snp_type`, `strand` and `topbot`, which only the original layouts have. It fills them with `NA`. A population name in `##populations` that is not a column stops the run.
