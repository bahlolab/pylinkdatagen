# pylinkdatagen

`linkdatagen` prepares family SNP genotypes for linkage analysis. It checks sex and Mendelian consistency, thins markers to one informative SNP per genetic-map bin so that linkage equilibrium approximately holds, and writes input files for MERLIN, ALLEGRO, MORGAN, PLINK and other linkage programs.

It is a Python port of [LINKDATAGEN](https://bioinf.wehi.edu.au/software/linkdatagen/) (Bahlo and Bromhead, 2009; Smith et al., 2011), extended to the GRCh38 and T2T-CHM13 reference genomes and to PLINK 1 and PLINK 2 data.

!!! warning "Under development"
    No analysis commands are available yet. Until the first release, use the Perl LINKDATAGEN.

::: linkdatagen
