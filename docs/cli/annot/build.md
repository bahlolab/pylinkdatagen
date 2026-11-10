# linkdatagen annot build

Builds a version-2 annotation from sites tables (one row per biallelic SNV with ALT allele frequencies per population) and a genetic map. Positions that appear more than once are dropped as split multiallelic sites, alleles are ordered alphabetically so frequencies are of allele B, and genetic positions are interpolated from the map. `--build` must be GRCh37 or GRCh38 or an alias such as `hg38`; the canonical name is written to the header. The header date comes from `SOURCE_DATE_EPOCH` when it is set, so rebuilding the same inputs gives the same file.

::: linkdatagen annot build
