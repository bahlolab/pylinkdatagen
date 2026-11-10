# linkdatagen annot build

Builds a version-2 annotation from sites tables (one row per biallelic SNV with ALT allele frequencies per population) and a genetic map. Alleles are ordered alphabetically so frequencies are of allele B, and genetic positions are interpolated from the map. `--build` must be GRCh37 or GRCh38 or an alias such as `hg38`; the canonical name is written to the header. The header date comes from `SOURCE_DATE_EPOCH` when it is set, so rebuilding the same inputs gives the same file.

## Which sites are dropped

Two rules decide which sites leave the table before it is written.

Positions that appear more than once in the sites tables are always dropped. These are split multiallelic sites where more than one ALT allele passed the frequency filter.

A sites table holds only the panel records that passed its frequency filter, so a site whose second ALT allele is rare, or that sits inside an indel or structural variant, still looks biallelic. Given the whole panel with `--panel-vcf` (sites-only VCF or BCF files, one per chromosome is fine), the build also drops a site when the panel has

- another SNV record at the same position, at any allele frequency (reported as `same_pos_snv`);
- an indel, MNP or structural variant record at the same position, at any allele frequency (`same_pos_other`);
- a record covering the site from upstream with allele frequency at least `--min-span-af` (default 0.01; `inside_deletion`). A deletion, MNP or complex record covers the bases after its first one, up to the length of its REF allele; a symbolic `<DEL>` covers the bases after its position up to its `INFO/END`. Duplications, inversions, insertions and other structural variants never cover a site.

Records are matched on chromosome, position, REF and ALT; IDs are ignored. A record without an `INFO/AF` counts at the same position but never covers a site. The command prints how many positions each rule drops (a position can be counted under more than one), and the header gains a `##panel_filter=conflicts_removed; min_span_af=...` line after `##panel` so the annotation records that the rule was applied.

For the 1000 Genomes 30x panel, `scripts/annotation/grch38_1kg_sites.sbatch` writes the genotype-free copies alongside the sites tables (`grch38_1kg_panel.sbatch` makes them from panel VCFs already downloaded). On chromosomes 1 and 22 the check removes 4 to 7% of sites, mostly inside common deletions, and with them more than half of the Mendel errors seen in a trio taken from the panel.

This rule has no counterpart in LINKDATAGEN r997, whose annotations came from genotyping arrays.

::: linkdatagen annot build
