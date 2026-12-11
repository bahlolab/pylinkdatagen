# Differences from the Perl

pylinkdatagen aims to give the same results as LINKDATAGEN r997, the February 2016 Perl release. Where r997 has a bug, pylinkdatagen fixes it, and this page records every such difference. A few entries keep an r997 rule on purpose, or under a named option such as `--sex-check off` (entries 16, 37, 38, 39 and 40); each of these says so. [Getting r997 results](r997.md) gives the options of `linkdatagen run` that match r997 apart from the entries below. It also describes the tests of that match.

Each entry has a number that stays fixed, so it can be cited in issues and release notes. Gaps in the numbering (10 to 12 and 26) are problems in the Perl's messages or unused code that have no effect on output and so do not arise in the port.

Behaviour that r997 never had is not listed here. One example is the panel conflict check of [`annot build`](cli/annot/build.md), which applies only to annotations built from sequencing panels.

The Status column says whether the new behaviour is implemented and tested yet. Done means the behaviour is implemented, documented and covered by a test, including for an entry that keeps the r997 behaviour.

## Marker selection and outputs

| # | r997 | pylinkdatagen | Status |
| --- | --- | --- | --- |
| 1 | `-minDist 0` selects no SNPs. | Selects the best SNP in each bin. | Done |
| 2 | `-popHetTest` restricts every output to SNPs with 0.4 ≤ p ≤ 0.6, not just the test. | Only the test uses the restriction. | Planned |
| 3 | Missing genotypes at selected SNPs are written as homozygous AA. | Written as missing. | Planned |
| 4 | The last SNP of each chromosome is put in a bin on its own. | Binned like any other SNP. | Done |
| 5 | The MERLIN writer compares each chromosome's first marker with its last, so a chromosome whose first and last markers share a genetic position gets a numbered first position. | Compares adjacent markers only. | Done |
| 6 | ALLEGRO, PREST and MORGAN files round allele frequencies to two decimals, so rare alleles print as 0.00. | Four decimals, kept away from 0 and 1. | Planned |
| 7 | Some lines of `missingMarkers.txt` are malformed. | A well-formed tab-separated file. | Planned |
| - | SNPs with equal heterozygosity, or at the same position, are ordered by Perl's hash order, which changes between runs. | Ties are broken by heterozygosity, then position, then SNP name. | Done |
| 49 | r997 leaves the Y and MT markers out of the ordered, selected and linkage files, but still reads them. It writes `chrX_SNPs.txt`, `chrY_SNPs.txt` and `chrMT_SNPs.txt`, gives each individual a Y call rate in `chrY_CallRatePerSample.txt`, and counts the Y and MT markers in `MendelErrorsPerSNP.txt`. | `linkdatagen run` reads autosomes and X only. It writes none of the three marker tables, leaves `chrY_CallRatePerSample.txt` empty, and counts only autosomal and X markers in `MendelErrorsPerSNP.txt`. | Done |
| 50 | `selectedSNPs.txt` lists the selected markers in Perl's hash order, which the tie-break patch does not fix and which Python cannot reproduce. | The markers are listed in selection order, by chromosome and then position. The set of markers is the same. | Done |
| 14 | `-bestPopTest` reuses genotypes that earlier steps have already wiped. | Works on an unmodified copy. | Planned |
| 15 | fastPHASE output ignores `-regions`. | Respects `-regions`. | Planned |

## Quality checks

| # | r997 | pylinkdatagen | Status |
| --- | --- | --- | --- |
| 16 | One sample failing the sex check stops the whole run, and so does a sex whose X heterozygosity z-scores cannot be computed (r997 divides by zero). | Warns by default (`--sex-check warn`), including when the z-scores of one sex cannot be computed, and then scores the other sex. `--sex-check fail` stops as r997 does, and `--sex-check off` never stops on the z-scores. | Done |
| 17 | Heterozygous male genotypes in the pseudoautosomal regions count as errors. | Planned: the pseudoautosomal regions will be treated as autosomal (issue #7). For now `run` drops them; see [the known limitation](wgs.md#known-limitation-the-x-pseudoautosomal-regions-are-dropped). | Planned |
| 36 | `-removeWFHBS` counts a family with no genotyped member as homozygous by state at every SNP, so the default union removes every SNP. | Only families with a genotyped member are tested. | Done |
| 37 | The Mendel check treats a genotyped individual of unknown sex (0) as a female on X, so a male's hemizygous calls count as errors against his father and the markers are removed. | Under the default `--sex-check warn`, `linkdatagen run` warns and sets that individual's X calls to missing in every output before the Mendel check, which can change which markers are removed and selected. `--sex-check off` keeps the r997 behaviour. | Done |
| 38 | The per-individual error count in `MendelErrorsPerSample.txt` adds the heterozygous X calls of every individual not recorded as female. A male's heterozygous X calls are also removed as errors, but those of an individual of unknown sex are kept, so they raise the count without being errors at any marker. | The count follows r997's rule, so the number is the same under `--sex-check off`. Under the default `warn` the X calls of an individual of unknown sex are already missing (entry 37), so they add nothing. The rule is kept because it only affects this table and flags the individual whose sex needs fixing. | Done |

## Reading inputs

| # | r997 | pylinkdatagen | Status |
| --- | --- | --- | --- |
| 8 | The check for an empty annotation never fires for the legacy Affymetrix and Illumina layouts, so the run carries on with no SNPs. | An empty annotation is an error for every layout. | Done |
| 9 | With a legacy Illumina annotation (`-data i` with `-chip 1` to `6`), `chrX_SNPs.txt`, `chrY_SNPs.txt` and `chrMT_SNPs.txt` are written by looking each SNP up under column 1 (`Probe_set_ID`), but the SNP is stored under column 2 (`rs_name`). r997 looks the probe ID up in a hash keyed by rs name, so a row whose two columns differ is lost, or replaced by the SNP whose rs name equals that probe ID. The tables are empty when no probe ID is an rs name, as in the probe ID test scenario. The shipped annotations (`annot610.txt`, `annot1m.txt`, `annotCyto12.txt`, `annotOmniEx.txt`) have them equal, so the bug does not show on them. | The row is written from the SNP's own entry, so the tables are filled however the two columns relate. Their fields are as r997 prints them, except that the first and seventh fields hold the rs name (entry 48). | Done |
| 13 | A pedigree given with a directory path breaks the output file names. | Output names use the file name stem. | Done |
| 18 | `-callDir` is joined to file names as a plain string, so it must end in `/`. | A directory or a prefix. | Done |
| 19 | A pedigree's first line is taken as a header if it contains no digit. | An explicit rule. | Done |
| 28 | With Illumina FinalReports, the universal HapMap annotations (`-chip 7` or `8`) give 0 usable SNPs, and the run exits successfully with empty outputs. | The universal annotations work with FinalReports, and an empty marker set is an error. | Done |
| 29 | BRLMM and CRLMM rows that are short, non-integer or outside the code set are stored and counted as homozygous. | An error naming the line. | Done |
| 30 | Illumina samples are checked only by their total row count, and `-removeAIS` drops only SNPs missing from the last samples read. | Every sample must report the same SNPs; `-removeAIS` (`--common-snps` in `run`) keeps the SNPs common to all. In `linkdatagen run --finalreport` only, a SNP with an insertion or deletion call in any sample is dropped for all first, and `--common-snps` stops when no SNP is common. | Done |
| 31 | Allele frequencies outside [0, 1] are rejected only in universal annotations. | Rejected for every layout. | Done |
| 32 | When a legacy Illumina `SNP_type` cannot be parsed, the previous SNP's alleles are reused for recoding. | That SNP's calls become missing and are counted. | Done |
| 33 | Entries in a `-whichSamplesList` file keep a trailing carriage return, and blank lines in a `-data m` call file are read as records. | Carriage returns are stripped and blank lines skipped. | Done |
| 34 | When a pedigree has several errors, all checks run on each individual before moving to the next, so the error reported is the first individual's. | Each check runs over every individual before the next check, so a different error may be reported first. | Done |
| 44 | With Illumina FinalReports, an annotation SNP that every sample reports as missing (`--`) is still a marker. It counts in the ordering and the bins and can be selected, so a bin can be spent on a marker with no information. | A marker needs a call in at least one sample, as for VCF genotypes. `linkdatagen run --finalreport` drops the others, so the ordered, total and selected tables and the files written for MERLIN and PLINK can differ from r997. | Done |
| 45 | With Illumina FinalReports, `genotypeCallRateHomHetMiss.txt` counts every rs-named row of each file, including SNPs that are not in the annotation. | `linkdatagen run --finalreport` counts the annotation markers that were called, as it does for VCF genotypes. | Done |
| 46 | With Illumina FinalReports, `-callDir` takes one file per sample, and a file that holds several samples is read as one sample's. | A FinalReport may hold several samples, as a GenomeStudio project export does. `linkdatagen run --finalreport` tells the samples apart by the `Sample ID` column, wherever it is, and reads each file once. A sample that two files hold stops the run only when the pedigree uses it. | Done |
| 47 | With a legacy Illumina annotation whose `Probe_set_ID` differs from its `rs_name`, r997 matches FinalReport rows by `rs_name` but looks the genotypes up by `Probe_set_ID` when it writes the PLINK and MERLIN `.ped` files. It finds none, so every marker is written as homozygous AA, and the genotypes in those files are lost. The `.map`, `.dat` and `.freq` files and the tables are not affected. The shipped annotations have the two equal, so the bug does not show on them. | The `.ped` files hold the genotypes. | Done |
| 48 | With a legacy Illumina annotation whose `Probe_set_ID` differs from its `rs_name`, r997 matches and orders markers by `rs_name` but names them by `Probe_set_ID` in most outputs: `MendelErrors.txt`, `orderedSNPs.txt` (the SNP and rs columns), `selectedSNPs.txt`, `plink.map`, the MERLIN `.map`, `.dat` and `.freq` files, and the ALLEGRO `.dat` files. It names them by `rs_name` in `familySpecificMendelianErrorGenotypesWiped.txt`. The X, Y and MT tables would print `Probe_set_ID` too, if r997 filled them (entry 9). The shipped annotations have the two equal, so the difference does not show on them. | Every output names a marker by `rs_name`, the name used for matching and ordering. This is the same as r997 whenever the two columns are equal. | Done |

## Sequencing data (vcf2linkdatagen and the devel branch)

These entries cover `vcf2linkdatagen.pl` in r997 and features that exist only on the unreleased `devel` branch of the Perl, which is the reference for multi-sample VCF and PLINK input.

The `--absent-as-ref` option of the port has no Perl counterpart and so has no entry. It calls homozygous reference where a sample has no record, but only inside a sample's `--callable` BED or within `--absent-window` of its own usable calls, and it refuses to run on a gVCF, because a gap between gVCF records means no coverage (see [Call filters](wgs.md#call-filters)). Without it an absent record is a missing call, as in the Perl.

| # | Perl | pylinkdatagen | Status |
| --- | --- | --- | --- |
| 20 | vcf2linkdatagen recodes alleles with a table left over from a previous site. | Each site is recoded from its own alleles. | Done |
| 21 | samtools mpileup sites with `FQ == 0` are still called, because the skip flag is set after the genotype is kept. | `FQ` is not read (entry 40), so such sites are called, and filtered on FILTER, depth and GQ like any other. | Done |
| 22 | `devel` drops chromosome X from VCF input. | Kept. | Done |
| 23 | `devel` in practice needs `-rs_index`. | Matching by position works. | Done |
| 24 | `devel` discards a site when one sample fails a filter. | Only that sample is set to missing. | Done |
| 25 | `devel` divides missingness by the number of files rather than samples. | Divides by the number of samples. | Planned |
| 27 | A multi-allelic or haploid `GT` stops the run. | Haploid calls count as homozygous; at a multi-allelic record the site's own ALT is counted and carriers of other alleles are set missing. | Done |
| 35 | Records are looked up only by the site's own position and indel records are skipped, so a deletion that starts upstream and spans the site is never seen, and a carrier keeps the call from the site's record. | A sample whose passing call carries a deletion, MNP or complex allele, or a symbolic `<DEL>` or `<CN0>`, that removes the site is set missing there, overriding the site's own record, a gVCF reference block and `--absent-as-ref` (see [Call filters](wgs.md#call-filters)). | Done |
| 39 | The FILTER column is never read, so every record is used whatever its FILTER value. | A record whose FILTER is not `PASS` (or `.`) is unused by default, and it counts once in `vcf.failed_filter` when it is at an annotation site (a non-PASS record that only spans sites is not counted). DeepVariant's `RefCall` is accepted as a valid reference call, and `--keep-filtered` uses every record. | Done |
| 40 | A record is skipped on INFO values under both callers: any INFO text containing `INDEL`, `MQ` below `-min_MQ` (a record without `MQ` reads as 0, so it is skipped), and `PV4` p-values below their thresholds. `-vc mpileup` also skips on depth from `DP4` below `-mindepth`, on a missing `FQ` and on the absolute value of `FQ` below `-min_FQ`. | No INFO field is tested. Calls are filtered on FILTER (entry 39), on depth (`FORMAT/DP`, or `FORMAT/MIN_DP`, entry 42) and on `FORMAT/GQ`, where the file's header declares it. Like r997, the port does not use indel records as calls, but it decides this from REF and ALT, so an SNV record is called whatever its INFO says. | Done |
| 41 | gVCF records are not understood. A record whose ALT has several alleles, which includes every `<NON_REF>` ALT such as `G,<NON_REF>`, is skipped whole, so a variant in a gVCF is lost. A reference block with a `<NON_REF>` ALT is skipped too, and a block with ALT `.` gives a call only at its first position, and only if the record passes the INFO filters of entry 40 (for example an `-vc mpileup` all-sites record). GATK reference blocks carry no `MQ`, so `-vc ug` gives no call from them at all. | A `<NON_REF>` or `<*>` ALT is read as an extra allele with no base, so the variant is called. A reference block gives homozygous reference calls at every annotation site it covers, where the sample's call passes the filters (see [Call filters](wgs.md#call-filters)). | Done |
| 42 | With `-vc ug` the depth filter reads `FORMAT/DP` only, and a record without it is skipped. | A sample's depth is its `FORMAT/DP`, or its `FORMAT/MIN_DP` where `DP` is absent or missing, so DeepVariant reference blocks, which carry only `MIN_DP`, are filtered on it. A record with neither field, or in a file whose header declares neither, gets no depth test and is still called. | Done |
| 43 | The REF base is never compared with the annotation. A genotype is built from the record's own bases and recoded by the annotation's alleles A and B in either order, so a record with REF and ALT swapped from the annotation is still called, and no run is stopped however many records disagree. A genotype that fits neither allele pair is set missing with a message, unless it matches a stale key left from an earlier site, in which case it is coded silently (entry 20). | The record's REF must equal the annotation's REF, compared without regard to case. A record that differs is counted in `vcf.ref_mismatch` and not called. When more than `--max-ref-mismatch` (default 1%) of at least 1,000 SNP records at annotation sites differ, the run stops, as that points to a different genome build. | Done |

## Reproducing an entry

Every entry marked Done has a test that checks the new behaviour. Entry 28 is also an oracle scenario (`illumina_famT_hapmap2u` in `tests/oracle/scenarios.toml`) that shows the r997 behaviour; the others will gain a small scenario that reproduces the r997 behaviour with the Perl before the first release. See [Testing against the Perl](testing.md) for how to run them.
