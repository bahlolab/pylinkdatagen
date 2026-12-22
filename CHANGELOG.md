# Changelog

This file lists the changes that a user of `linkdatagen` can see, release by release. It is written by hand. The newest release is first. Numbers such as #152 are pull requests in the repository.

## 0.4.0 (2026-12-23)

This release is the first on PyPI, and the documentation is now a website. `linkdatagen check` reads the inputs of a run and reports the first error, and `linkdatagen annot fetch` downloads a release annotation. `linkdatagen run` writes MORGAN input files and sex-specific MERLIN maps, and reads a VCF with a record for every marker about three times as fast. A benchmark script times the tool against r997. The four annotations are the same as in v0.3.0.

### Added

- `linkdatagen check ped`, `check annot` and `check geno` read a pedigree, an annotation or genotype files (`--vcf` or `--finalreport`) with the readers of `run`, and print a summary or the first error. They write no files (#236).
- `linkdatagen run --sex-from-x` sets the sex of each genotyped individual recorded as unknown from the X-to-autosome heterozygosity ratio, when the ratio is clearly male or female and the individual has enough calls. Other individuals keep their sex, and the run records the changes in `sex_inferred` in `run.json`. Without the option nothing changes (#239).
- `linkdatagen run --prog morgan` writes the input files of MORGAN's `lm_markers` program to `morgan/`: a parameter, pedigree and marker file for each chromosome, `input.seeds` and `runmorgan.sh`, in the format of r997. `--morgan-penetrances`, `--morgan-disease-freqs`, `--morgan-iterations` and `--morgan-burn-in` set the analysis values, which default to r997's. Allele frequencies print with four decimals instead of two. The marker files break long lines, because MORGAN 2.9 stops on a line of more than 2,000 characters, and the run warns when a chromosome has more than the 500 markers that MORGAN 2.9 reads. The parameter files name an output pedigree file, which MORGAN needs when the pedigree file lists a child before a parent (#237, #243).
- The documentation is a website at https://bahlolab.github.io/pylinkdatagen/. It shows the docs of the release that was published last (#230, #233).
- Each release is uploaded to PyPI after a person publishes it, so `uv tool install pylinkdatagen` installs the released version (#234).
- `linkdatagen annot fetch NAME` downloads a release annotation from the GitHub release of the installed version, checks its SHA-256 against the `.sha256` file and keeps it in the cache. `--release` picks another release, and `--list` prints the names (#227).
- `linkdatagen run --sex-specific-map` writes the MERLIN `.map` files with female and male positions from the `cm_female` and `cm_male` columns of a version-2 annotation, beside the sex-averaged `cm`. Without the option the maps are as before (#221).
- `linkdatagen run` has `--random-snp`, which chooses a random marker in each bin instead of the most heterozygous one, and `--seed`, which sets the seed of that choice (default 12345, as in r997). The random numbers are those of Perl's `rand`. The choice can differ from r997 in the last bin of a chromosome and in the bins after it, because the port bins the last marker of a chromosome with the others (#223).
- `scripts/annotation/morgan_check.sbatch` runs `lm_markers` of MORGAN 2.9 on the files of `--prog morgan` for the Platinum Pedigree and checks that the planted traits give a LOD peak at their locus. `scripts/build_morgan.sh` downloads and builds MORGAN 2.9 (#244).
- `scripts/benchmark.py` times `linkdatagen` against r997 on the same inputs and the same machine, and compares their outputs. Its `small` suite runs the Smith et al. families A and T, and `docs/benchmarks.md` says how to run it (#225).
- The `vcf` suite of `scripts/benchmark.py` times the two VCF readers on chromosomes 22 and X of the 1000 Genomes CEU trio on hg19. `scripts/benchmark.py prepare --suite vcf` makes its inputs from the public reads (#245).
- The `genome` suite of `scripts/benchmark.py` runs the same trio on chromosomes 1 to 22 and X. `run --r997-limit SECONDS` stops an r997 run at a time limit and keeps its row in the report, `prepare --jobs` sets the BAM windows read at a time, r997 can run in an apptainer image named by `PYLINKDATAGEN_ORACLE_SIF`, and `scripts/annotation/benchmark_genome.sbatch` runs a suite as a Slurm job (#248).

### Changed

- `linkdatagen run --vcf` reads the records with no ALT allele in batches, as it reads the SNP records. A VCF that holds a record for every marker is read about three times as fast: the `vcf` benchmark suite fell from 39 s to 13 s, with the same outputs (#247).

### Fixed

- `linkdatagen run --finalreport` stops with the message that the annotation contains no usable SNPs when the annotation file has a header line and no rows, where it ended in a traceback before (#228).

## 0.3.0 (2026-12-21)

This release reads the probe names of several Global Screening Array versions as one marker, reads VCF files faster, and checks VCF indexes and annotation files more closely. The two GSA annotations gain an `aliases` column. The two genome-wide annotations are the same as in v0.2.0.

### Added

- `annot from-manifest` keeps the probe names that it drops as copies of another marker at the same position and alleles in a new `aliases` column of the annotation, and counts them in its report (`union.alias_names`). `linkdatagen run --finalreport` reads a row under an alias name as a row of its marker, so a family typed on several chip versions keeps one marker per site, and `run.json` counts these rows in `finalreport.rows_read_through_alias`, `finalreport.alias_rows_with_kept_name` and `finalreport.alias_conflicts` (#211).
- A new page, "The annotation file format", describes the columns, header lines, missing values, and allele and position conventions of the annotation file that `linkdatagen run` reads (#197).
- The testing page reports the linkage disequilibrium between adjacent selected markers in 13 populations of the 1000 Genomes panel. The outputs page recommends `--min-dist 0.3` for a family from an admixed or founder population (#193).
- The testing page reports how the VCF readers of r997 and of `linkdatagen` compare on the same hg19 calls of the 1000 Genomes CEU trio. The two readers give the same genotype at 99.0% to 99.6% of the markers and different genotypes at none. (#202)
- The testing page explains where the LOD curves of r997 on hg19 and of `linkdatagen` on GRCh38 differ outside the peaks. The two programs select different markers in many bins, with the same genotypes at the markers that both select. The differences stay when both programs work on hg19, and they fall from 5% to 14% of the genome to about 1% when `linkdatagen` gets the genetic map and the CEU frequencies of the r997 annotation. The newer map and frequencies are therefore the cause, through the choice of markers, and not the genome build (#206).

### Changed

- `annot build` and `annot from-manifest` now read the length of a `<DEL>` allele with `SVTYPE=DEL` and no `INFO/END` from `INFO/SVLEN` without `--phase3-deletions`, so the panel filter drops the sites such a deletion covers. A record with `END` is read as before; `--phase3-deletions` still adds the `<CN0>` alleles and the `<DEL>` alleles without `SVTYPE=DEL` (#213).
- `linkdatagen run` reads VCF records faster: the read of a trio VCF at whole-genome density takes about one third of the time (2.1 to 2.9 times faster in a test with 323,000 records), and the output is unchanged (#212).
- `--freq` writes `alleleFreqs.txt` faster and with less memory on large runs, and `run.json` records whether `--freq` was given in the new field `founder_frequencies`. The output is unchanged (#205).
- The tutorial downloads the annotation with `curl` from the plain release links. The route with an access token is gone, because the repository is public.

### Fixed

- `linkdatagen run` compares the number of records that it reads on each contig of an indexed VCF or BCF with the count that the index holds, and stops when they differ. An old index that gives the right first record but other records later, which the run read before with no message, now stops it (#216).
- In a panel record with several ALT alleles, a single `INFO/SVLEN` value now gives the length of its one symbolic allele, such as `<DEL>`, when the record has no `INFO/END`. Before, the value was not used. On the 1000 Genomes panels of the releases, every such record has `END`, so the annotations do not change (#216).
- A VCF record of one base whose only ALT alleles are `<NON_REF>` or `<*>` (GATK `-ERC BP_RESOLUTION`, raw `bcftools mpileup`) is now compared with the annotation REF base, as a record with no ALT is, and counts in `vcf.ref_mismatch` or among the records compared. It no longer replaces the SNP call of the same file at the same site, and its carriers of a non-reference allele are set missing (#214).
- The option tables on the command pages now show `<CN0>`, `<DEL>` and `<NON_REF>` in help text as text. Before, the browser read them as HTML tags, so `--phase3-deletions` lost `<CN0>` and `<DEL>` struck through the rest of its cell (#213).
- A population test run with no autosomal site, such as `--regions X` on a variant-only VCF, now measures call coverage on every site and gives the low-coverage warning (#208).
- With `--phase3-deletions`, a fractional or infinite SVLEN in a panel record no longer counts as a deletion length; the record is read as having no SVLEN (#208).
- `linkdatagen run --finalreport` now stops on a version-2 array annotation with `topbot` = `B` and on a legacy Illumina annotation row that is shorter than the first data row (the message names the file and line). A legacy annotation with `#` lines before its header is now read correctly (#210).
- With `--finalreport`, `--regions` now drops annotation rows before a repeated marker keeps its last row, as r997 does, so the last row inside the regions is used. On both routes the frequency range check and the stop on an emptied annotation look only at rows on chromosomes 1 to 22 and X inside `--regions`; on the `--finalreport` route they still include the X pseudoautosomal rows. On the `--vcf` route the X pseudoautosomal rows are now dropped before `--min-maf` and `--max-maf` act, so `markers.pseudoautosomal_dropped` in `run.json` can be larger with those options, and a frequency out of range on a pseudoautosomal row no longer stops the run. The run settings reject a `min_maf` or `max_maf` outside 0 to 0.5 or a minimum above the maximum (#198).
- `linkdatagen run` no longer writes the per-chromosome MERLIN files of a chromosome with no selected marker, for example `merlin_23_<stem>.in` when `--regions` names X and no X marker is selected. MERLIN could only stop on them. A rerun into an existing folder removes the earlier per-chromosome input files of a chromosome that the run is asked for and does not write. The run prints one warning that names the chromosomes left out (#196).
- The pedigree reader names the file and the line in its row messages and skips blank lines, so an extra newline at the end no longer stops the run. It skips blank lines before the header, strips a UTF-8 byte order mark, and counts lines by newline only. It takes the first non-blank line as a header only when it starts with `#`, or its first field is `FID` (any case) and the line is not a valid data row (six fields with sex 0, 1 or 2), so a first individual whose family ID starts with or is `FID` is kept (#195).
- `linkdatagen annot from-manifest` writes the report only after the annotation is complete, so a failed annotation write no longer leaves a new report beside an older `--out`. When the report cannot be written, `--out` is not replaced. A PLUS or MINUS probe now takes part in the allele comparison between manifests. A probe with an empty `IlmnStrand` is counted under `no_snv_alleles`. (#200)
- `examples/plot_lod.py` stops with a one-line message, not a traceback, for a table with no numeric POS, two headers that differ only by case, or a negative cM position. It leaves an empty MODEL label out of the title and places chromosome names in two rows by their distance on the axis (#209).
- The message for too many REF mismatches no longer says that a higher `--max-ref-mismatch` gives wrong calls. It says that the run never calls a record with a wrong REF, so those sites are lost, and that the calls that remain can still be wrong when the cause is the strand or the build. The PLINK data and troubleshooting pages explain the contig-length check of a plink2 export made with `--fa`, and the wrong-strand sign (#209).

## 0.2.0 (2026-12-18)

This release adds GRCh37 and SNP array data. Array data come as a VCF exported from PLINK files or as Illumina FinalReports.

### Added

- GRCh37 annotation. The release holds `grch37_1kg_p3_decode2019.tsv.gz`, built from the 1000 Genomes phase 3 panel with the deCODE 2019 map lifted to hg19. `docs/annotations.md` describes the build, and `linkdatagen annot build` has a new option, `--phase3-deletions`, for that panel (#158, #167).
- PLINK data. `docs/plink.md` gives the plink2 export that sets the REF allele from a FASTA. When a VCF from PLINK fails the REF check, the error message now names this route (#161).
- `linkdatagen annot from-manifest` builds an array annotation from Illumina manifest CSV files, such as the public Global Screening Array (GSA) files. One annotation can hold several chip versions (#152, #163).
- GSA annotations. The release holds `grch37_gsa_v1-v4_1kg_p3_decode2019.tsv.gz` and `grch38_gsa_v1-v4_1kg30x_decode2019.tsv.gz` for GSA v1.0 to v4.0 FinalReports on GRCh37 and on GRCh38 (#179).
- `linkdatagen run --finalreport` reads version-2 array annotations, from `annot convert-legacy` or `annot from-manifest`. With an annotation from a manifest, it also reads markers whose name is not an rs ID (#139, #152).
- `--min-maf` and `--max-maf` keep markers by minor allele frequency, as `-minMAF` and `-maxMAF` do in the Perl tool (#148).
- `--freq` writes the founder allele frequencies to `alleleFreqs.txt`. Every run now writes `plink/plink.frq`, the panel frequencies of the selected markers (#150).
- `--pop-het-test` and `--best-pop-test` write the population tests of the Perl tool, `popHetTest.txt` and `bestPopTest.txt`. If these tests rest on few called sites, the run warns (#153).
- `examples/plot_lod.py` draws one genome-wide LOD plot from the MERLIN tables of a run (#164).
- `scripts/annotation/validate_1kg_trio.sbatch` runs a 1000 Genomes trio on either build and writes a summary table (#162).
- The repository has issue forms for a bug report and a feature request, and the bug report form asks for the version, the command and the kind of input. The package metadata gains keywords, classifiers and links to the repository, the issues and the changelog (#185).
- Credits and attribution. `docs/credits.md` names all the copyright holders of LINKDATAGEN and cites the main methods and data that the documentation names. `docs/annotations.md` lists the sources of the annotation data. The repository gains a `NOTICE` and a `CITATION.cff`, and the wheel and the source archive contain the licence and the notice (#174).
- The release script `scripts/annotation/release_gsa_annotation.sbatch` takes `BUILD=GRCh38` and then builds the Global Screening Array annotation `grch38_gsa_v1-v4_1kg30x_decode2019.tsv.gz` from the four public GRCh38 manifests. `BUILD=GRCh37` is still the default (#179).

### Changed

- The tutorial gives the browser download of the annotation first and has shorter steps (#169).
- The README describes the install from the public repository at a release tag.
- Each release from this one on holds all the annotations. The GRCh38 file, `grch38_1kg30x_decode2019.tsv.gz`, is the same file as in 0.1.0.
- `linkdatagen annot convert-legacy` keeps the rs name in the `rsid` column. A file converted with 0.1.0 has the probe ID there, and the run warns about it. Convert the original annotation again with this version (#138).
- `linkdatagen run` needs less memory to read a version-2 annotation. It parses the file in blocks and keeps the text copies of frequencies only for the chosen population. With the genome-wide GRCh37 annotation and array data of a trio (390,453 VCF records), the peak fell from 34 GB to 15 GB, so the run now fits in 16 GB. Its outputs are identical (#182, closes #171).
- `linkdatagen run` stops with a message that names the annotation file and the line when a row has the wrong number of columns, which is how a file that was cut short ends. It also stops with a clear message when a compressed annotation ends early, and when a value is not a number (#182).
- The differences page now says that FinalReports do not work with the universal HapMap annotations (divergence 28 is Planned, not Done), and the README says that PLINK data work through a VCF exported with plink2. `docs/r997.md` lists every option and output format of r997 and says whether the port has it (#176).

### Fixed

- `linkdatagen run` now stops with a one-line message that names the file when a `--vcf` file cannot be read as a VCF or BCF (a file of another kind, an empty file, a file that was cut short, or a folder), and when the pedigree file has no individual. Before, the first ended in a cyvcf2 traceback, and the second in a message that did not name the file (#186).
- A VCF record of one base with no ALT or only a `*` ALT, as `bcftools call` writes at a covered site, is now compared with the annotation REF base. A mismatch counts in `vcf.ref_mismatch` and the record gives no homozygous reference call. Reference blocks are unchanged (#173).
- A one-base record with no ALT or only a `*` ALT no longer replaces the call of a SNP record of the same file at the same site, as when `bcftools norm -m-` splits a `G A,*` site. A sample that carries the `*` allele is missing there, as in the unsplit record. Before, the reference call replaced the SNP call when the SNP record came first (#173).
- The run now checks the index of each indexed VCF or BCF. It stops, naming the file, when the index does not return the first record of the file, when it lists a requested contig on which the file has no record, or when it cannot be read. It warns when the index is older than the file. These checks do not catch every wrong index, so index a file again after any change to it (#173).
- The generated MERLIN `.in` scripts no longer move `param.tbl` or share the `wiped.*` files, so scripts for different chromosomes can run at the same time in one folder. Each script stops with a message that names `param.tbl` when the file is missing, and runs its error check and pedwipe in a folder of its own named `wipe_` and the script prefix. The commands work in sh, bash, zsh, csh and tcsh, and the README now says to run a script as `bash -e` (#175, divergence 61).
- The genome MERLIN script leaves out the autosome or X half when that half has no marker, because MERLIN and MINX stop on a data file with no marker and the script would end before the other analysis (#175, divergence 63).
- The generated READMEs now say that the folder with `merlin`, `minx` and `pedwipe` must be on the `PATH` by its full name, because the scripts run them from a subfolder, and the genome README advises `bash -e` (#175).
- `linkdatagen run` with the MERLIN output stops before it writes anything when the pedigree file name has a space, a wildcard or another character outside unaccented (ASCII) letters, digits, `.`, `_` and `-`, because the generated scripts remove and move files by that name. Rename the file and run again. A run with `--prog plink` accepts any name (#175, closes #177, divergence 62).

### Known limits

- The GSA annotation has no run on real FinalReports of the full chip, because no public family has such data.
- The GRCh37 annotation was checked with 1000 Genomes phase 3 genotypes of a trio.

## 0.1.0 (2026-12-11)

The first release. It ports `linkdatagen` from Perl (LINKDATAGEN r997) and extends it to GRCh38.

- `linkdatagen run` reads a pedigree, an annotation, and genotype calls from per-sample gVCFs, joint-called VCFs or BCFs on GRCh38. It checks sex, relatedness, Mendelian consistency and the choice of population. It selects one marker per genetic-map bin and writes MERLIN and PLINK files.
- `linkdatagen run --finalreport` reads Illumina FinalReports with the original LINKDATAGEN build 37 annotations, as the Perl tool does.
- `linkdatagen annot build` builds a version-2 annotation from a panel and a genetic map. `linkdatagen annot convert-legacy` converts an original Illumina annotation to version 2.
- The release holds the GRCh38 annotation, `grch38_1kg30x_decode2019.tsv.gz`, built from the 1000 Genomes 30x panel with the deCODE 2019 map.
- The outputs match the Perl tool on public test data, apart from the differences listed in `docs/divergences.md`.
