# The annotation file format

This page describes the annotation file that `linkdatagen run` reads. Use it to check a release file, or to make your own. [Building the annotations](annotations.md) says how the release files are built. This page says what is in them.

An annotation (version 2) is a gzipped, tab-separated text file with three parts: header lines that start with `##`, one column line that starts with `#`, and one row for each marker. The command `linkdatagen annot build` writes one for a sequenced panel, `linkdatagen annot from-manifest` writes one for a genotyping array, and `linkdatagen annot convert-legacy` converts an original LINKDATAGEN Illumina chip file.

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
| `##build` | all | The genome build of the positions: `GRCh37` or `GRCh38`. The run reads it, see below. |
| `##panel` | all | The reference panel that the frequencies come from. For an array annotation it also names the manifests. For a converted legacy file it names the source file. |
| `##source` | `convert-legacy` | The name of the legacy file that was converted. |
| `##source_sha256` | `convert-legacy` | The SHA-256 checksum of that file. A FinalReport run uses it, see below. |
| `##ambiguous` | `convert-legacy` | `dropped` or `kept`: whether the strand-ambiguous A/T and C/G SNPs were left out. |
| `##non_rs_dropped` | `convert-legacy` | The number of source rows left out because their ID is not an rs-like name. |
| `##panel_filter` | `build` and `from-manifest`, when the panel VCFs are given | How sites were removed where the panel has other records. `conflicts_removed` means that a site was dropped if the panel has another record at the same position, or if a short deletion or a structural deletion with a frequency of at least `min_span_af` covers it. The text `phase3_deletions` is added when `--phase3-deletions` was set. |
| `##genetic_map` | all | The genetic map that gave the `cm` column. |
| `##frequencies` | all | What the population columns hold. The text ends in `allele=B`: the frequencies are for allele B. |
| `##populations` | all | The population columns, in file order, separated by commas. Each one must be a column. |
| `##created` | all | The build date and the tool, as `YYYY-MM-DD; tool=linkdatagen <version>`. If the environment variable `SOURCE_DATE_EPOCH` is set, its date is used, so that a build can be repeated byte for byte. |
| `##manifest` | `from-manifest` | The manifest file names, separated by commas. |
| `##manifest_sha256` | `from-manifest` | The SHA-256 checksum of each manifest, in the same order. |

`linkdatagen run` copies the header lines into `run.json`, under `annotation` (see [Outputs](outputs.md)). `linkdatagen run` uses the five lines below, and the others record where the file came from.

- `##linkdatagen_annotation` and `##populations` are read with the file. The run stops on another version, and on a population that is not a column.
- `##build` is needed when X markers are left after the run filters the annotation, and it is also used for the VCF check. The accepted names are `GRCh37`, `GRCh38`, and the aliases `hg19`, `b37`, `hs37` and `hg38`, in any case and with a suffix such as `GRCh38.p14`. The run drops the markers in the pseudoautosomal regions of X for this build, and stops with an error that lists the known builds if the name is missing or is not one of these. Without X markers, the run does not need the name. With `--vcf`, the run stops when the contig lengths in a VCF match a build other than this one. It skips that check when the build is absent or unknown.
- `##manifest` marks an array annotation that `from-manifest` wrote. A FinalReport run then keeps every marker name, not only the names that look like `rs123`.
- `##source_sha256` marks a file that `convert-legacy` wrote. If a FinalReport run finds markers there whose `rsid` differs from their `id`, it warns that the file may come from `convert-legacy` in version 0.1.0 and should be converted again.

## Columns

The column line starts with `#`, and the names are separated by tabs. The fixed columns come first, then the optional sex-specific maps, then the optional `aliases` column, then one column for each population.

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
| `aliases` | no | Other probe names of the marker, sorted and joined by `;`, or `NA`. `annot from-manifest` writes it for the names it dropped as copies of the marker at one position and pair of alleles. A FinalReport run reads a row under an alias name as a row of the marker. An alias must belong to one marker and must not be the `id` of any row, or `linkdatagen run --finalreport` stops. If the column is missing, the reader fills it with `NA`. |
| a population name | one or more | The frequency of allele B in that population. The names are the ones in `##populations`. |

`annot build` and `annot from-manifest` round `cm`, `cm_male`, `cm_female` and the frequencies to six decimals. `convert-legacy` rounds the genetic positions only, and writes each frequency as one minus the source text, exactly.

The reader reads `chrom`, `id`, `rsid`, `ref`, `alt`, `allele_a` and `allele_b` as text. It reads `pos` as an integer, and `cm`, `cm_male`, `cm_female` and the frequencies as numbers. It also keeps `pos`, `cm` and the frequency of the chosen population as written, so that the tables of `linkdatagen run` print them as they appear in the file.

### Missing values

The reader treats `NA` and an empty field as missing. The builders write `NA`. A row without a chromosome or a position stops the run. A file with no rows stops it as well.

### Alleles and frequencies

Allele A is the alphabetically smaller of `ref` and `alt`, and allele B is the larger one. A population column holds the frequency of allele B. When `alt` is allele B, this is the frequency of the alternate allele. When `ref` is allele B, the builder writes one minus the alternate allele frequency. Positions, `ref` and `alt` are on the forward strand of the build, as in the panel VCF. Genotype code `2` in the output counts two copies of allele B.

`annot build` drops every position that has more than one record in the sites table, so a position with a split multiallelic site is not in the file.

### Array annotations

An array annotation has no panel alleles: the columns `ref` and `alt` are present but `NA` in every row. Its `allele_a` and `allele_b` are the two alleles of the marker on the Top strand of the array. Such a file works with `--finalreport` only. With `--vcf`, `linkdatagen run` stops, because a VCF call cannot be matched without a reference allele. A file that has `ref` and `alt` for any row is a panel annotation, and `--finalreport` stops on it. For a FinalReport run, the reader turns the frequencies into allele A frequencies, to follow the original LINKDATAGEN, which works with the frequency of allele A for array data.

## Original LINKDATAGEN annotation files

`linkdatagen annot convert-legacy` and `linkdatagen run --finalreport` read one kind of file from the original Perl LINKDATAGEN: the legacy Illumina annotation, such as `annot610.txt`. No other original layout is accepted. The code can parse the Affymetrix and the universal (MPS) layouts, which the tests use to compare with the Perl, but both commands stop with an error on them.

A legacy Illumina file is tab-separated and has one header line. The reader uses that line to recognise the layout, so its first field must be `Probe_set_ID` and one field must be named `SNP_type`. It reads the rows after it by position, not by name, The number of fields comes from the first data row. The reader stops if that number is not the number of columns below, or if a later row has more fields. A later row with fewer fields also stops the read, and the message names the file and the line. Lines that start with `#` may come before the header line. The columns are, in this order:

1. the probe ID (`rsid`, the name the reader gives this column);
2. the rs name (`id`, the name the reader gives this column);
3. the chromosome (`chrom`), with or without a `chr` prefix, which the reader removes;
4. the strand (`strand`);
5. the genetic position (`cm`), from HapMap II;
6. the position (`pos`), on GRCh37;
7. the alleles (`SNP_type`), two alleles such as `T/G`. The tool complements both alleles when they are out of alphabetical order, to get the Top-strand alleles;
8. one frequency for each of the 11 HapMap populations `CEU`, `ASW`, `CHB`, `CHD`, `GIH`, `JPT`, `LWK`, `MEX`, `MKK`, `TSI` and `YRI`, in that order. Each is the frequency of allele A.

A position, genetic position or frequency that is not a number is missing. The files write these as `NA` or `-`, and a chromosome of `---` is missing too.

By default `convert-legacy` keeps a row only if all of these hold:

- the rs name has an `r` or `s` before a digit;
- the chromosome is not missing and not `0`, and the position is not missing and not `0`;
- `SNP_type` gives two different bases;
- the SNP is not strand-ambiguous (A/T or C/G). The option `--keep-ambiguous` keeps these.

It writes the frequencies of allele B as one minus the source text, calculated in decimal so that no digit is lost. Its output has `##build=GRCh37`, and the `##source`, `##source_sha256`, `##ambiguous` and `##non_rs_dropped` lines in the table above.

## The columns `snp_type`, `strand` and `topbot`

The builders do not write `snp_type`, `strand` or `topbot`, and a version-2 file needs none of them. If a version-2 file lacks them, the reader fills them with `NA`, as it does for a missing `rsid`. If a hand-made file has them, the reader keeps them as text, and a run does nothing with `snp_type` or `strand`. A FinalReport run stops, and names the file and the first marker, if a marker that the run uses has `topbot` = `B` (a marker with no frequency for `--pop`, on Y or MT, with a non-rs name in a file that keeps only rs names, or outside `--regions` is not used), because a version-2 file must give its alleles on the Top strand.
