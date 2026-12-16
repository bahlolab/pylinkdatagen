# linkdatagen annot build

Builds a version-2 annotation from sites tables (one row per biallelic SNV with ALT allele frequencies per population) and a genetic map. Alleles are ordered alphabetically so frequencies are of allele B, and genetic positions are interpolated from the map. `--build` must be GRCh37 or GRCh38 or an alias such as `hg38`; the canonical name is written to the header. The header date comes from `SOURCE_DATE_EPOCH` when it is set, so rebuilding the same inputs gives the same file.

## Which sites are dropped

Two rules decide which sites leave the table before it is written.

Positions that appear more than once in the sites tables are always dropped. These are split multiallelic sites where more than one ALT allele passed the frequency filter.

A sites table holds only the panel records that passed its frequency filter, so a site whose second ALT allele is rare, or that sits inside an indel or structural variant, still looks biallelic. Given the whole panel with `--panel-vcf` (sites-only VCF or BCF files, one per chromosome is fine), the build also drops a site when the panel has

- another SNV record at the same position, at any allele frequency (reported as `same_pos_snv`);
- an indel, MNP or structural variant record at the same position, at any allele frequency (`same_pos_other`);
- a record covering the site from upstream with allele frequency at least `--min-span-af` (default 0.01; `inside_deletion`). A deletion, MNP or complex record covers the bases after its first one, up to the length of its REF allele; a symbolic allele of a record with `SVTYPE=DEL` covers the bases after its position up to its `INFO/END`. Duplications, inversions, insertions, copy-number records and other structural variants never cover a site.

`--phase3-deletions` widens the last rule to the way 1000 Genomes phase 3 writes structural variants. There an ALT allele's copy number is per haplotype, so `<CN0>` (no copy on that haplotype) is a deletion even inside a multiallelic copy-number record. With the option, a `<CN0>` or `<DEL>` allele (or a subtype of `<DEL>`) is a deletion whatever the record's `SVTYPE`, and a deletion without `INFO/END` covers the bases up to its position plus the absolute `INFO/SVLEN`. The option is off by default because other callers use `<CN0>` for a sample's total copy number, where a one-copy loss is `<CN1>` and is not counted. When it is on, the `##panel_filter` line ends in `; phase3_deletions`. In a multi-ALT record the `SVLEN` fallback needs `END` or a per-ALT `SVLEN`, because a single `SVLEN` value is ignored there.

Records are matched on chromosome, position, REF and ALT; IDs are ignored. A record without an `INFO/AF` counts at the same position but never covers a site. The command prints how many positions each rule drops (a position can be counted under more than one), and the header gains a `##panel_filter=conflicts_removed; min_span_af=...` line after `##panel` so the annotation records that the rule was applied.

For the 1000 Genomes 30x panel, `scripts/annotation/grch38_1kg_sites.sbatch` writes the genotype-free copies alongside the sites tables (`grch38_1kg_panel.sbatch` makes them from panel VCFs already downloaded), and `grch37_1kg_sites.sbatch` does the same for phase 3 on GRCh37. [Building the annotations](../../annotations.md) describes both builds. On chromosomes 1 and 22 the check removes 4 to 7% of sites, mostly inside common deletions, and with them more than half of the Mendel errors seen in a trio taken from the panel.

This rule has no counterpart in LINKDATAGEN r997, whose annotations came from genotyping arrays.

::: linkdatagen annot build
