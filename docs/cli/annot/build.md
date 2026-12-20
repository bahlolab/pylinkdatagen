# linkdatagen annot build

This command builds an annotation from sites tables and a genetic map. A sites table has one row per biallelic SNV, with the ALT allele frequency in each population. The command puts the two alleles in alphabetical order, so each frequency is that of allele B. It interpolates the genetic positions from the map.

`--build` is GRCh37, GRCh38 or an alias such as `hg38`. The header holds the standard name. If you set `SOURCE_DATE_EPOCH`, the header uses that date, so the same inputs give the same file.

## Which sites are dropped

The command always drops a position that appears more than once in the sites tables. Such a position has several ALT alleles that passed the frequency filter.

A sites table holds only the records that passed its frequency filter. A site can therefore look biallelic when the full panel has a rare second allele, an indel or a structural variant there. To remove such sites, give the full panel with `--panel-vcf`. The files need no genotypes, and you can give one file per chromosome. The command then also drops a site in these cases:

- `same_pos_snv`: the panel has another SNV at the position, at any frequency.
- `same_pos_other`: the panel has an indel, MNP or structural variant at the position, at any frequency.
- `inside_deletion`: a deletion, MNP or complex record that starts before the site covers it, with an allele frequency of at least `--min-span-af` (0.01 by default).

A `SVTYPE=DEL` record covers the bases up to its `INFO/END`, or up to its position plus `INFO/SVLEN` when it is a `<DEL>` allele without `END`. Other structural variants, such as duplications, inversions and insertions, never cover a site.

### `--phase3-deletions`

Use this option with a 1000 Genomes phase 3 panel. Phase 3 writes some deletions as `<CN0>` alleles inside copy-number records, and the default rule misses them. With this option, every `<CN0>` or `<DEL>` allele is a deletion, whatever its `SVTYPE`, and one without `INFO/END` ends at its position plus `INFO/SVLEN`.

Without this option, a `<DEL>` allele with `SVTYPE=DEL` and no `INFO/END` already ends at its position plus `INFO/SVLEN`, because VCF 4.4 and later panels may leave out `END`. A record with `END` uses `END`. In a record with several ALT alleles, a single `SVLEN` value belongs to its one symbolic allele, such as `<DEL>`. If the record has more than one symbolic allele, the value is not used.

Do not use this option with other panels, because other callers use `<CN0>` for the total copy number of a sample.

### How the filter matches and reports

The command matches records on chromosome, position, REF and ALT, and ignores IDs. A record without `INFO/AF` counts at its own position but never covers a site. The command prints the number of positions that each rule drops, and one position can count under several rules. The header records the filter in its `##panel_filter` line, which ends in `; phase3_deletions` when you use that option.

On chromosomes 1 and 22 of the 1000 Genomes 30x panel, the filter removes 4 to 7% of the sites, mostly inside common deletions. In a trio from that panel, this also removes more than half of the Mendel errors. The original LINKDATAGEN has no such filter. [Building the annotations](../../annotations.md) describes the scripts that prepare the panel files.

::: linkdatagen annot build
