# pylinkdatagen

`linkdatagen` prepares family SNP genotypes for linkage analysis. It checks sex, relatedness and Mendelian consistency, thins markers to one informative SNP per genetic-map bin which is meant to keep the selected markers close to linkage equilibrium (this is not measured, see [Known limits](limits.md)), and writes input files for MERLIN and PLINK.

It is a Python port of [LINKDATAGEN](https://bioinf.wehi.edu.au/software/linkdatagen/) (Bahlo and Bromhead, 2009; Smith et al., 2011), extended to the GRCh38 reference genome and to calls from whole-genome sequencing. Support for T2T-CHM13 and a direct reader for PLINK 1 and PLINK 2 files are planned but not implemented yet. PLINK data work through a VCF exported with plink2 (see [PLINK data](plink.md)). The inputs are VCF, BCF, gVCF and Illumina FinalReports, and the outputs are MERLIN and PLINK files.

## What works today

- `linkdatagen run` reads a pedigree and VCF, BCF or gVCF files on GRCh38 or hg19, and a version-2 annotation. It writes the QC tables, the selected markers, and MERLIN and PLINK files, with `.in` scripts that run MERLIN's error check and analysis.
- `linkdatagen annot build` builds a version-2 annotation from a panel and a genetic map. [Building the annotations](annotations.md) describes the GRCh38 and GRCh37 annotations built from 1000 Genomes and the deCODE map.
- `linkdatagen annot convert-legacy` converts an original LINKDATAGEN Illumina annotation (GRCh37) to version 2.
- `linkdatagen annot from-manifest` builds a version-2 array annotation from an Illumina manifest CSV, such as the public Global Screening Array files, on GRCh37 or GRCh38.
- The pedigree, annotation and call readers, the selection and the checks match the Perl `r997-tiebreak` exactly on public test data, apart from the documented [differences](divergences.md). The GRCh38 route has been checked by comparing LOD scores with hg19 results and on multi-generation families. [Testing against the Perl](testing.md) describes the checks and their results.
- The tool is not yet public. You install it from the private GitHub repository at a release tag. Each release from v0.2.0 on holds a genome-wide annotation for GRCh38 and for GRCh37, and a Global Screening Array annotation for GRCh37.

## Where to start

- New to the tool: follow the [tutorial](tutorial.md), which goes from install to a MERLIN LOD table on a small simulated family.
- Whole-genome sequencing data: read [Linkage from whole-genome sequencing](wgs.md).
- Array data as PLINK files: read [PLINK data](plink.md).
- Array data as Illumina FinalReports: read [Linkage from Illumina FinalReports](finalreport.md).
- Before you rely on a result: read the [known limits](limits.md), which say what each can do to a LOD score.
- After a run: [Outputs of `linkdatagen run`](outputs.md) names every file, and [Troubleshooting](troubleshooting.md) says what to do when a check fails.

::: linkdatagen
