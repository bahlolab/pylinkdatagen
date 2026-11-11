# Differences from the Perl

pylinkdatagen aims to give the same results as LINKDATAGEN r997, the February 2016 Perl release. Where r997 has a bug, pylinkdatagen fixes it by default, and this page records every such difference. Default mode is therefore not a drop-in replacement for r997. `--compat r997` reproduces r997's behaviour for the bugs marked "Reproduced" below, so that a published analysis can be rerun; bugs marked "Fixed" in that column are fixed in compat mode too, usually because the r997 behaviour crashes, produces empty output or silently corrupts data.

Each entry has a number that stays fixed, so it can be cited in issues and release notes. Gaps in the numbering (10 to 12 and 26) are problems in the Perl's messages or unused code that have no effect on output and so do not arise in the port.

Behaviour that r997 never had is not listed here. One example is the panel conflict check of [`annot build`](cli/annot/build.md), which applies only to annotations built from sequencing panels.

The Status column says whether the new behaviour is implemented and tested yet. pylinkdatagen is under development, so most entries are still planned.

## Marker selection and outputs

| # | r997 | pylinkdatagen | `--compat r997` | Status |
| --- | --- | --- | --- | --- |
| 1 | `-minDist 0` selects no SNPs. | Selects the best SNP in each bin. | Fixed | Done |
| 2 | `-popHetTest` restricts every output to SNPs with 0.4 ≤ p ≤ 0.6, not just the test. | Only the test uses the restriction. | Fixed | Planned |
| 3 | Missing genotypes at selected SNPs are written as homozygous AA. | Written as missing. | Fixed | Planned |
| 4 | The last SNP of each chromosome is put in a bin on its own. | Binned like any other SNP. | Reproduced | Done |
| 5 | The MERLIN writer compares each chromosome's first marker with its last, so a chromosome whose first and last markers share a genetic position gets a numbered first position. | Compares adjacent markers only. | Reproduced | Done |
| 6 | ALLEGRO, PREST and MORGAN files round allele frequencies to two decimals, so rare alleles print as 0.00. | Four decimals, kept away from 0 and 1. | Reproduced | Planned |
| 7 | Some lines of `missingMarkers.txt` are malformed. | A well-formed tab-separated file. | Reproduced | Planned |
| - | SNPs with equal heterozygosity, or at the same position, are ordered by Perl's hash order, which changes between runs. | Ties are broken by heterozygosity, then position, then SNP name. | Not reproducible | Done |
| 14 | `-bestPopTest` reuses genotypes that earlier steps have already wiped. | Works on an unmodified copy. | Fixed | Planned |
| 15 | fastPHASE output ignores `-regions`. | Respects `-regions`. | Fixed | Planned |

## Quality checks

| # | r997 | pylinkdatagen | `--compat r997` | Status |
| --- | --- | --- | --- | --- |
| 16 | One sample failing the sex check stops the whole run. | Warns by default (`--sex-check warn`). | Fixed | Done |
| 17 | Heterozygous male genotypes in the pseudoautosomal regions count as errors. | The pseudoautosomal regions are treated as autosomal. | Fixed | Planned |

## Reading inputs

| # | r997 | pylinkdatagen | `--compat r997` | Status |
| --- | --- | --- | --- | --- |
| 8 | The check for an empty annotation never fires for the legacy Affymetrix and Illumina layouts, so the run carries on with no SNPs. | An empty annotation is an error for every layout. | Fixed | Done |
| 9 | The legacy Illumina X, Y and MT tables are filled from the wrong column. | The correct column. | Fixed | Planned |
| 13 | A pedigree given with a directory path breaks the output file names. | Output names use the file name stem. | Reproduced for bare file names | Done |
| 18 | `-callDir` is joined to file names as a plain string, so it must end in `/`. | A directory or a prefix. | Prefix | Done |
| 19 | A pedigree's first line is taken as a header if it contains no digit. | An explicit rule. | Legacy rule | Done |
| 28 | With Illumina FinalReports, the universal HapMap annotations (`-chip 7` or `8`) give 0 usable SNPs, and the run exits successfully with empty outputs. | The universal annotations work with FinalReports, and an empty marker set is an error. | Fixed | Done |
| 29 | BRLMM and CRLMM rows that are short, non-integer or outside the code set are stored and counted as homozygous. | An error naming the line. | Fixed | Done |
| 30 | Illumina samples are checked only by their total row count, and `-removeAIS` drops only SNPs missing from the last samples read. | Every sample must report the same SNPs; `-removeAIS` keeps the SNPs common to all. | Fixed | Done |
| 31 | Allele frequencies outside [0, 1] are rejected only in universal annotations. | Rejected for every layout. | Fixed | Done |
| 32 | When a legacy Illumina `SNP_type` cannot be parsed, the previous SNP's alleles are reused for recoding. | That SNP's calls become missing and are counted. | Fixed | Done |
| 33 | Entries in a `-whichSamplesList` file keep a trailing carriage return, and blank lines in a `-data m` call file are read as records. | Carriage returns are stripped and blank lines skipped. | Fixed | Done |
| 34 | When a pedigree has several errors, all checks run on each individual before moving to the next, so the error reported is the first individual's. | Each check runs over every individual before the next check, so a different error may be reported first. | Same as default | Done |

## Sequencing data (vcf2linkdatagen and the devel branch)

These entries cover `vcf2linkdatagen.pl` in r997 and features that exist only on the unreleased `devel` branch of the Perl, which is the reference for multi-sample VCF and PLINK input.

| # | Perl | pylinkdatagen | `--compat r997` | Status |
| --- | --- | --- | --- | --- |
| 20 | vcf2linkdatagen recodes alleles with a table left over from a previous site. | Each site is recoded from its own alleles. | Fixed | Planned |
| 21 | samtools mpileup sites with `FQ == 0` are still called. | Skipped. | Fixed | Planned |
| 22 | `devel` drops chromosome X from VCF input. | Kept. | Fixed | Planned |
| 23 | `devel` in practice needs `-rs_index`. | Matching by position works. | Fixed | Planned |
| 24 | `devel` discards a site when one sample fails a filter. | Only that sample is set to missing. | Fixed | Planned |
| 25 | `devel` divides missingness by the number of files rather than samples. | Divides by the number of samples. | Fixed | Planned |
| 27 | A multi-allelic or haploid `GT` stops the run. | Haploid calls count as homozygous; at a multi-allelic record the site's own ALT is counted and carriers of other alleles are set missing. | Fixed | Done |
| 35 | Records are looked up only by the site's own position and indel records are skipped, so a deletion that starts upstream and spans the site is never seen, and a carrier keeps the call from the site's record. | A sample whose passing call carries a deletion, MNP or complex allele, or a symbolic `<DEL>` or `<CN0>`, that removes the site is set missing there, overriding the site's own record, a gVCF reference block and `--absent-as-ref` (see [Call filters](wgs.md#call-filters)). | Fixed | Done |

## Reproducing an entry

Every entry marked Done has a test that checks the new behaviour. Entry 28 is also an oracle scenario (`illumina_famT_hapmap2u` in `tests/oracle/scenarios.toml`) that shows the r997 behaviour; the others will gain a small scenario that reproduces the r997 behaviour with the Perl before the first release. See [Testing against the Perl](testing.md) for how to run them.
