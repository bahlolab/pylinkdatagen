# pylinkdatagen

`linkdatagen` prepares family SNP genotypes for linkage analysis. It checks sex and Mendelian consistency, thins markers to one informative SNP per genetic-map bin so that linkage equilibrium approximately holds, and writes input files for MERLIN, ALLEGRO, MORGAN, PLINK and other linkage programs.

This is a Python port of [LINKDATAGEN](https://bioinf.wehi.edu.au/software/linkdatagen/) from the Bahlo lab at WEHI, extended to the GRCh38 and T2T-CHM13 reference genomes and to PLINK 1 and PLINK 2 data.

**Status:** under development; no analysis commands yet. Until the first release, use the Perl LINKDATAGEN.

## Development

```sh
uv sync
uv run pre-commit install
uv run pytest
uv run linkdatagen --help
```

Compatibility with the Perl tool is tested against a containerised copy of it running on public test data; see [docs/testing.md](docs/testing.md).

## Credits

LINKDATAGEN was written by Melanie Bahlo, Catherine Bromhead and colleagues at WEHI. If you use pylinkdatagen, please also cite the original papers below. Every intentional difference from the Perl is listed in [docs/divergences.md](docs/divergences.md). The port is being written with the help of an AI coding assistant and checked against the Perl itself; [docs/credits.md](docs/credits.md) says how.

## References

- Bahlo M, Bromhead CJ (2009). Generating linkage mapping files from Affymetrix SNP chip data. *Bioinformatics* 25(15):1961-1962.
- Smith KR, Bromhead CJ, Hildebrand MS, et al. (2011). Reducing the exome search space for Mendelian diseases using genetic linkage analysis of exome genotypes. *Genome Biology* 12:R85.

## Licence

GPL-2.0-or-later.
