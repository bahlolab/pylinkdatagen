# pylinkdatagen

`linkdatagen` prepares family SNP genotypes for linkage analysis. It checks sex, relatedness and Mendelian consistency (whether each child's genotypes fit the parents). It then selects one informative SNP per bin of the genetic map. The aim is markers that are close to linkage equilibrium (statistically independent). This is not measured yet (see [issue #77](https://github.com/bahlolab/pylinkdatagen/issues/77)). Finally, it writes input files for MERLIN and PLINK.

It is a Python port of [LINKDATAGEN](https://bioinf.wehi.edu.au/software/linkdatagen/) (Bahlo and Bromhead, 2009; Smith et al., 2011). The port adds support for the GRCh38 reference genome and for calls from whole-genome sequencing. It reads VCF, BCF, gVCF and Illumina FinalReport files. If you have PLINK files, export a VCF with plink2 first (see [PLINK data](plink.md)).

## What works today

- `linkdatagen run` reads a pedigree, an annotation and genotype calls on GRCh38 or GRCh37 (hg19). The calls are VCF, BCF, gVCF or Illumina FinalReport files. It writes QC tables, the selected markers, MERLIN and PLINK files, and scripts that run MERLIN.
- `linkdatagen annot build` builds an annotation from a reference panel and a genetic map. [Building the annotations](annotations.md) describes the annotations that we built from 1000 Genomes and the deCODE map.
- `linkdatagen annot convert-legacy` converts an original LINKDATAGEN Illumina annotation (GRCh37) to the version 2 format that this tool uses.
- `linkdatagen annot from-manifest` builds an array annotation from an Illumina manifest CSV, such as the public Global Screening Array files, on GRCh37 or GRCh38.

On public test data, the readers, the marker selection and the checks match the Perl `r997-tiebreak` exactly, apart from the documented [differences](divergences.md). For GRCh38, we compared LOD scores with hg19 results and ran the tool on multi-generation families. [How linkdatagen is tested](testing.md) gives the results.

You install the tool from GitHub at a release tag, as the [tutorial](tutorial.md) shows. Each release from v0.2.0 on holds genome-wide annotations for GRCh38 and GRCh37, and a Global Screening Array annotation for GRCh37.

## Where to start

- If you are new to the tool, follow the [tutorial](tutorial.md). It goes from the install to a MERLIN LOD table on a small simulated family.
- If you have whole-genome sequencing data, read [Linkage from whole-genome sequencing](wgs.md).
- If you have array data as PLINK files, read [PLINK data](plink.md).
- If you have array data as Illumina FinalReports, read [Linkage from Illumina FinalReports](finalreport.md).
- After a run, read [Outputs of `linkdatagen run`](outputs.md), which describes every file. If a check fails, read [Troubleshooting](troubleshooting.md).

::: linkdatagen
