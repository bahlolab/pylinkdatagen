# Building the annotations

`linkdatagen run` reads a version-2 annotation: one row per SNP with its position, alleles, genetic positions and allele frequencies in each 1000 Genomes population. This page describes how the two genome-wide annotations are built from public data with `linkdatagen annot build`, and how they differ. The second to last section describes the Global Screening Array annotation of the release, which is an array annotation, and the last section lists the data sources and how to cite them. Both genome-wide annotations use the same rules: biallelic SNVs only, a minor allele frequency of at least 0.05 in at least one continental group, and the panel-conflict filter described under [`linkdatagen annot build`](cli/annot/build.md#which-sites-are-dropped).

| | GRCh38 | GRCh37 |
| --- | --- | --- |
| File | `grch38_1kg30x_decode2019.tsv.gz` | `grch37_1kg_p3_decode2019.tsv.gz` |
| `##build` | GRCh38 | GRCh37 |
| Panel | 1000 Genomes 30x (NYGC), 3,202 samples including relatives, all of which give the frequencies | 1000 Genomes phase 3 (release 20130502), 2,504 samples |
| Genetic map | deCODE 2019, native GRCh38 | deCODE 2019, lifted from GRCh38 to GRCh37 |
| Sites script | `scripts/annotation/grch38_1kg_sites.sbatch` | `scripts/annotation/grch37_1kg_sites.sbatch` |
| Map script | `scripts/annotation/decode_map.py` | `decode_map.py`, then `lift_map.py` |

Both annotations name chromosomes 1 to 22 and X without a `chr` prefix, whatever the panel uses, because `annot build` strips the prefix. `linkdatagen run` matches VCF chromosomes with or without the prefix, so either naming in the calls works with either annotation. The run takes the X pseudoautosomal regions from the `##build` line and knows them for both builds (on GRCh37, X:60,001-2,699,520 and X:154,931,044-155,260,560).

## GRCh38

The sites come from the phased 1000 Genomes 30x panel. `grch38_1kg_sites.sbatch` downloads one chromosome per array task, writes a sites table with the ALT allele frequency for all samples, each continental group and each population, and writes a copy of the panel without genotypes for the conflict filter. `decode_map.py` integrates the deCODE 2019 recombination-rate tracks that UCSC hosts into Eagle-format maps (sex-averaged, paternal and maternal). `release_annotation.sbatch` runs `annot build` on all of them.

## GRCh37

### Sources

- Panel: 1000 Genomes phase 3, `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/`. Autosomes are `ALL.chr<N>.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz`, X is `ALL.chrX.phase3_shapeit2_mvncall_integrated_v1c.20130502.genotypes.vcf.gz`, and the sample groups come from `integrated_call_samples_v3.20130502.ALL.panel`. The sites script compares each download with the MD5 that EBI lists for it in `vol1/ftp/current.tree`, checks its size and gzip integrity, and writes a `.sha256` file beside it as the record.
- Genetic map: the deCODE 2019 GRCh38 maps from `decode_map.py`, lifted with the UCSC chain `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz`.

### Frequencies on X

Phase 3 calls males as haploid on X outside the pseudoautosomal regions, and both sexes as diploid inside them. `bcftools +fill-tags`, which recomputes the frequencies from the genotypes, counts one allele for a haploid call, so a male counts once and a female twice. The recomputed `AF` matched the panel's own `INFO/AF` at all 26,496 biallelic SNVs in two test regions of X (one at the edge of PAR1, one in the X-specific region). The sample panel file gives one sample (HG02300) the wrong sex, as EBI's 2025 README notes, but the frequencies use the ploidy of the calls, not that file.

### Structural variants in the conflict filter

Phase 3 writes deletions as `<CN0>` alleles with `SVTYPE=DEL`, and also as the `<CN0>` allele of multiallelic copy-number records (`SVTYPE=CNV`, and a few with `SVTYPE=DUP`). Its deletion records carry `INFO/END`, and its `INFO/SVLEN` is filled only for mobile-element insertions. In phase 3 an ALT allele's copy number is per haplotype, so `<CN0>` means the haplotype carries no copy, which is a deletion. By default `annot build` only counts symbolic alleles of `SVTYPE=DEL` records as deletions, which misses the `<CN0>` alleles of copy-number records. The GRCh37 build therefore passes `--phase3-deletions`, which counts every `<CN0>` allele (and any `<DEL>` allele) as a deletion that covers the bases up to `END`, or up to the position plus the absolute `SVLEN` when `END` is missing. Common deletions and copy-number losses then remove the SNVs inside them, as `<DEL>` records do on GRCh38. The option is not used for GRCh38, so that build is unchanged: the 30x panel writes deletions as `<DEL>` records with `SVTYPE=DEL`, and other callers use `<CN0>` for a sample's total copy number, where a one-copy loss is `<CN1>`. The header of the GRCh37 annotation records the option in its `##panel_filter` line. On phase 3 chromosome 22 the panel has 502 `<CN0>` deletion records and 63 copy-number records with a `<CN0>` allele. There the filter removes 7,356 of the 148,626 sites in the sites table (4.9%). Of these, 2,174 lie only inside the `<CN0>` alleles of copy-number records, such as the common GSTT1 deletion (allele frequency 0.51) and the losses around 25.7 to 25.9 Mb, and would be kept if those alleles were not counted as deletions.

### Lifting the genetic map

deCODE published its 2019 maps on GRCh38 only. `scripts/annotation/lift_map.py` moves each map point to GRCh37 with the UCSC chain and keeps its genetic position. It drops a point that does not map, maps to more than one place, maps to another chromosome (including the alternative haplotypes of hg19), maps on the minus strand of the chain (its segment is inverted between the builds), repeats the GRCh37 position and genetic position of an earlier point (the first is kept), or breaks the order of position and genetic position on GRCh37. For the last rule it keeps the largest set of points in which the genetic position never decreases as the GRCh37 position rises, so when a segment is moved between the builds, the larger side keeps its points and the others, which can be the stretch the segment jumps over, are dropped, and the interpolation runs straight across the gap. The rate column is recomputed from the kept points. The script writes the counts per map and chromosome to `decode2019_hg19_liftover_counts.tsv`. It also checks the chain file against the SHA-256 it was written for (`14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1`) and stops when they differ; `--chain-sha256` accepts a newer chain on purpose.

Lifting the December 2026 copies of the maps gave these counts:

| Map | Points | Unmapped | Another chromosome | Inverted | Repeated | Out of order | Kept |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Sex-averaged | 2,292,394 | 3,123 | 184 | 1,650 | 0 | 217 | 2,287,220 |
| Paternal | 2,244,446 | 3,031 | 184 | 1,610 | 0 | 213 | 2,239,408 |
| Maternal | 2,292,394 | 3,123 | 184 | 1,650 | 0 | 219 | 2,287,218 |

No point mapped to more than one place, and no two points landed on the same GRCh37 position with the same genetic position. The drops were 0.2% of the points, and the total length of every chromosome in cM is unchanged, since the end points of each chromosome map. Chromosomes 1, 10 and 9 lose the most points (1,068, 934 and 764 on the sex-averaged map). The paternal map has no X, as on GRCh38.

### Building it

The person running the build sets `OUT` to a new folder for the GRCh37 inputs, `G38` to the folder that already holds the GRCh38 inputs (with the deCODE maps in `meta/`), and `SRC` to a checkout of the release tag. Submit from a folder outside the checkout, so that the Slurm logs do not make the checkout unclean (`release_annotation.sbatch` and `release_gsa_annotation.sbatch` stop on an unclean checkout):

```sh
# 1. Sites tables, panel copies and checksums, one task per chromosome.
sbatch --export=ALL,OUT=$OUT $SRC/scripts/annotation/grch37_1kg_sites.sbatch

# 2. The lifted maps (about a minute; the chain is downloaded into $OUT/meta).
sbatch --mem=4G --time=0:30:00 --output=lift_map_%j.log \
  --wrap "module load uv && uv run $SRC/scripts/annotation/lift_map.py $G38/meta $OUT/meta"

# 3. The annotation, after both jobs finish.
sbatch --export=ALL,BUILD=GRCh37,OUT=$OUT/release,SRC=$SRC,INPUTS=$OUT \
  $SRC/scripts/annotation/release_annotation.sbatch
```

The annotation is written to `$OUT/release/annot/grch37_1kg_p3_decode2019.tsv.gz` with its SHA-256 and a `compare.txt` summary. Its header names the build as GRCh37, the panel as `1000G_phase3_biallelic_snv_maf0.05`, the frequencies as `1000G_phase3`, and the map as the deCODE sex-averaged map lifted from hg38 to hg19.

### Known differences from GRCh38

- Phase 3 comes from low-coverage sequencing (about 7x) imputed and phased with SHAPEIT2 and MVNcall, while the 30x panel was called from high-coverage genomes. Phase 3 genotypes, and so its allele frequencies, are less accurate, most of all for rarer alleles and in regions that are hard to map. The 0.05 frequency floor keeps most of the affected sites out.
- The two panels hold different variant sets. Sites in one annotation but not the other, and frequencies that differ at shared sites, are expected.
- The genetic map is lifted, not native. Interpolated genetic positions closely match the GRCh38 ones at the same SNP, except near the dropped points, where the GRCh37 interpolation runs straight across the gap.
- Phase 3 has fewer and coarser structural variant calls than the 30x panel, so the conflict filter removes fewer sites inside deletions.

## The Global Screening Array annotation (GRCh37 and GRCh38)

The release holds an array annotation for Global Screening Array FinalReports on GRCh37, and the script below also builds one for GRCh38. It is not a third genome-wide annotation. `linkdatagen annot from-manifest` builds it from the genome-wide inputs of the same build and the four public manifests of the chip (v1.0 to v4.0). Download the manifests of the build into one folder, `$MANIFESTS`, under the names that Illumina publishes. The job checks their SHA-256 before it reads them.

| | GRCh37 | GRCh38 |
| --- | --- | --- |
| Manifests | `GSA-24v1-0_C1.csv`, `GSA-24v2-0_A1.csv`, `GSA-24v3-0_A1.csv`, `GSA-48v4-0_20085471_D1.csv` | `GSA-24v1-0_C2.csv`, `GSA-24v2-0_A2.csv`, `GSA-24v3-0_A2.csv`, `GSA-48v4-0_20085471_D2.csv` |
| `INPUTS` | the GRCh37 folder above | the GRCh38 folder (`sites/`, `panel/` and `meta/decode2019_*_hg38`) |
| Frequencies and map | 1000 Genomes phase 3, lifted deCODE map, `--phase3-deletions` | 1000 Genomes 30x, native deCODE map |
| File | `grch37_gsa_v1-v4_1kg_p3_decode2019.tsv.gz` | `grch38_gsa_v1-v4_1kg30x_decode2019.tsv.gz` |

The script `release_gsa_annotation.sbatch` takes `BUILD`, which is `GRCh37` (the default) or `GRCh38`. Any other value stops the job. For GRCh37:

```sh
sbatch --export=ALL,OUT=$OUT/release-gsa,SRC=$SRC,INPUTS=$OUT,MANIFESTS=$MANIFESTS \
  $SRC/scripts/annotation/release_gsa_annotation.sbatch
```

For GRCh38, name the build, point `INPUTS` at the GRCh38 inputs folder `$G38`, and write to a folder outside the GRCh37 tree. The same `$MANIFESTS` folder can hold the manifests of both builds, because their file names differ:

```sh
sbatch --export=ALL,BUILD=GRCh38,OUT=$G38/release-gsa,SRC=$SRC,INPUTS=$G38,MANIFESTS=$MANIFESTS \
  $SRC/scripts/annotation/release_gsa_annotation.sbatch
```

The GRCh38 build gives the same panel and map labels as the genome-wide GRCh38 annotation, so the two files describe the same inputs.

The job writes the annotation and its SHA-256 to `annot/` under its `OUT`. Beside them it writes `<stem>.report.json`, with the counts of `linkdatagen annot from-manifest`, and `<stem>.compare.txt`, a summary, where `<stem>` is the file name without `.tsv.gz`. [Linkage from Illumina FinalReports](finalreport.md#chips-without-an-original-annotation-the-global-screening-array) describes the markers that the annotation keeps.

## Data sources and attribution

The annotation files contain data derived from these sources. If you publish results that use an annotation file, cite the sources for its build.

- Genetic map (both builds): the deCODE 2019 map, from the recombination rate tracks of the UCSC Genome Browser. Halldorsson et al. 2019, Science 363:eaau1043, <https://doi.org/10.1126/science.aau1043>
- GRCh38 sites and frequencies: the 1000 Genomes 30x panel. Byrska-Bishop et al. 2022, Cell 185:3426-3440, <https://doi.org/10.1016/j.cell.2022.08.004>
- GRCh37 sites and frequencies: 1000 Genomes phase 3. The 1000 Genomes Project Consortium 2015, Nature 526:68-74, <https://doi.org/10.1038/nature15393>

The GRCh37 map positions were lifted from GRCh38 with the UCSC chain file `hg38ToHg19.over.chain.gz`. UCSC allows its liftOver chain files to be used and redistributed only for non-commercial use: <https://genome.ucsc.edu/license/>. The cM positions of both GRCh37 release files, the genome-wide annotation and the Global Screening Array annotation, were made with this chain. A commercial user should read the UCSC terms first, or use the GRCh38 annotation, whose map needed no chain.

The Global Screening Array annotation also uses marker names, positions and alleles from the public manifest files of the chip, which Illumina publishes. Check the terms that Illumina gives with those files before you redistribute an annotation built from them.
