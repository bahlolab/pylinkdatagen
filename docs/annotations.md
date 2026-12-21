# Building the annotations

`linkdatagen run` needs an annotation: a table of SNPs with their positions, alleles, genetic positions and population allele frequencies. Each release holds one for GRCh38, one for GRCh37, and one for the Global Screening Array on each build. If you use these files, you do not need to build anything.

The columns and header lines of the files are in [The annotation file format](annotation-format.md).

This page describes the data behind the annotations, and how to build them again from public data. The build scripts are Slurm jobs. The last section lists the data sources and how to cite them.

## The release annotations

| | GRCh38 | GRCh37 |
| --- | --- | --- |
| File | `grch38_1kg30x_decode2019.tsv.gz` | `grch37_1kg_p3_decode2019.tsv.gz` |
| `##build` | GRCh38 | GRCh37 |
| Panel | 1000 Genomes 30x (NYGC), 3,202 samples including relatives | 1000 Genomes phase 3 (release 20130502), 2,504 samples |
| Genetic map | deCODE 2019, native GRCh38 | deCODE 2019, lifted from GRCh38 to GRCh37 |
| Sites script | `scripts/annotation/grch38_1kg_sites.sbatch` | `scripts/annotation/grch37_1kg_sites.sbatch` |
| Map script | `scripts/annotation/decode_map.py` | `decode_map.py`, then `lift_map.py` |

The frequencies come from all samples in the panel. The annotations name chromosomes without a `chr` prefix, but your VCF files can use either form.

## Fetching a release annotation

`linkdatagen annot fetch` downloads one of the four release files and checks it. Run it with no name, or with `--list`, to print the names:

```sh
linkdatagen annot fetch --list
linkdatagen annot fetch grch38_1kg30x_decode2019
```

The name can have the ending `.tsv.gz` or not. The command takes the file from the release that matches the installed version. To use another release, give its tag with `--release`, for example `--release v0.3.0`. If the installed version has no published release yet, for example just before a release, the command says so, and you give the tag of a published release with `--release`.

The command reads the SHA-256 from the `.sha256` file of the release, downloads the annotation to a temporary name, checks it and then gives it its final name. It stores the file and its `.sha256` file in `$PYLINKDATAGEN_CACHE/annotations/<tag>/`. The default for `$PYLINKDATAGEN_CACHE` is `~/.cache/pylinkdatagen`. If the file is already there and matches its stored `.sha256` file, the command uses it without the network. You can therefore fetch the file on a machine with internet access and use it on a compute node without. The last line on standard output is the path of the file, so the command can fill `--annot`:

```sh
linkdatagen run --annot "$(linkdatagen annot fetch grch38_1kg30x_decode2019)" ...
```

`--out PATH` also copies the file to `PATH` and prints that path. See [`annot fetch`](cli/annot/fetch.md) for the options. If the command stops, see [the troubleshooting page](troubleshooting.md#annot-fetch-stops).

## How the GRCh37 annotation differs

If you can choose, use GRCh38. The GRCh37 annotation differs in these ways:

- Its frequencies are less accurate, most of all for rare alleles. Phase 3 comes from low-coverage sequencing (about 7x) with imputed genotypes, and the GRCh38 panel comes from high-coverage genomes.
- It holds a different set of sites, and the frequencies at shared sites can differ.
- Its genetic map is converted from GRCh38. The positions agree closely, except near the few map points that the conversion dropped.
- The phase 3 panel has fewer structural variants, so the filter removes fewer sites inside deletions.

## How the GRCh38 annotation is built

1. `grch38_1kg_sites.sbatch` downloads the phased 1000 Genomes 30x panel, one chromosome per task. It writes a sites table with the ALT allele frequency in each population, and a copy of the panel without genotypes.
2. `decode_map.py` converts the deCODE 2019 recombination rates from UCSC into genetic maps: sex-averaged, paternal and maternal.
3. `release_annotation.sbatch` runs `linkdatagen annot build` on these files.

## How the GRCh37 annotation is built

### Sources

- Panel: [1000 Genomes phase 3](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/). The script compares each download with the MD5 that EBI publishes.
- Genetic map: the GRCh38 deCODE maps, converted to GRCh37 with the [UCSC chain file](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz).

### Frequencies on X

Outside the pseudoautosomal regions, a male counts as one allele and a female as two. The frequencies that we calculated match those of the panel at all 26,496 SNVs in two test regions of X.

### Deletions

Phase 3 writes some deletions as `<CN0>` alleles in copy-number records. The build uses [`--phase3-deletions`](cli/annot/build.md#-phase3-deletions) to count them. On chromosome 22, the filter removes 7,356 of 148,626 sites (4.9%), and 2,174 of these are found only with this option.

### Converting the genetic map

`lift_map.py` moves each point of the map to GRCh37 and keeps its genetic position. It drops a point in these cases:

- The point has no position on GRCh37, or has more than one.
- The point moves to another chromosome.
- The point is in a segment that is inverted between the builds.
- The point repeats an earlier point.
- The point breaks the order of the genetic positions. The script then keeps the largest set of points that are in order.

Between the remaining points, `annot build` interpolates in a straight line. The script stops if the chain file is not the version that we used. To accept a newer file, give its SHA-256 with `--chain-sha256`.

These counts are from the copies of the maps that we downloaded in December 2026.

| Map | Points | Unmapped | Another chromosome | Inverted | Repeated | Out of order | Kept |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Sex-averaged | 2,292,394 | 3,123 | 184 | 1,650 | 0 | 217 | 2,287,220 |
| Paternal | 2,244,446 | 3,031 | 184 | 1,610 | 0 | 213 | 2,239,408 |
| Maternal | 2,292,394 | 3,123 | 184 | 1,650 | 0 | 219 | 2,287,218 |

The conversion dropped 0.2% of the points, and the length of each chromosome in cM did not change. The paternal map has no X on either build.

### Build commands

Set these variables first:

- `OUT`: a new folder for the GRCh37 files.
- `G38`: the folder with the GRCh38 files, which has the deCODE maps in `meta/`.
- `SRC`: a checkout of the release tag.

Submit the jobs from a folder outside the checkout. If the Slurm logs go into the checkout, the last job stops, because it needs a checkout without changes.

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

The last job writes the annotation, its SHA-256 and a summary (`compare.txt`) to `$OUT/release/annot/`.

## How the Global Screening Array annotation is built

`grch37_gsa_v1-v4_1kg_p3_decode2019.tsv.gz` is for Global Screening Array FinalReports on GRCh37. The job runs `linkdatagen annot from-manifest` on the GRCh37 files above and the four public manifests of the chip (v1.0 to v4.0). Download the manifests into one folder, `$MANIFESTS`, and keep the file names that Illumina uses. The job compares their SHA-256 with the expected values.

```sh
sbatch --export=ALL,OUT=$OUT/release-gsa,SRC=$SRC,INPUTS=$OUT,MANIFESTS=$MANIFESTS \
  $SRC/scripts/annotation/release_gsa_annotation.sbatch
```

The same job builds `grch38_gsa_v1-v4_1kg30x_decode2019.tsv.gz` with `BUILD=GRCh38`, the GRCh38 inputs folder as `INPUTS`, and the four GRCh38 manifests `GSA-24v1-0_C2.csv`, `GSA-24v2-0_A2.csv`, `GSA-24v3-0_A2.csv` and `GSA-48v4-0_20085471_D2.csv`. They can sit in the same `$MANIFESTS` folder as the GRCh37 files. Any other `BUILD` value stops the job.

```sh
sbatch --export=ALL,BUILD=GRCh38,OUT=$OUT/release-gsa38,SRC=$SRC,INPUTS=$G38,MANIFESTS=$MANIFESTS \
  $SRC/scripts/annotation/release_gsa_annotation.sbatch
```

The job writes the annotation, its SHA-256, the marker counts (`.report.json`) and a summary (`.compare.txt`) to `annot/` under its `OUT`. [Linkage from Illumina FinalReports](finalreport.md#chips-without-an-original-annotation-the-global-screening-array) describes the markers in it.

## Data sources and attribution

The annotation files contain data derived from these sources. If you publish results that use an annotation file, cite the sources for its build.

- Genetic map (both builds): the deCODE 2019 map, from the recombination rate tracks of the UCSC Genome Browser. Halldorsson et al. 2019, Science 363:eaau1043, <https://doi.org/10.1126/science.aau1043>
- GRCh38 sites and frequencies: the 1000 Genomes 30x panel. Byrska-Bishop et al. 2022, Cell 185:3426-3440, <https://doi.org/10.1016/j.cell.2022.08.004>
- GRCh37 sites and frequencies: 1000 Genomes phase 3. The 1000 Genomes Project Consortium 2015, Nature 526:68-74, <https://doi.org/10.1038/nature15393>

The GRCh37 map positions were lifted from GRCh38 with the UCSC chain file `hg38ToHg19.over.chain.gz`. UCSC allows its liftOver chain files to be used and redistributed only for non-commercial use: <https://genome.ucsc.edu/license/>. The cM positions of both GRCh37 release files, the genome-wide annotation and the Global Screening Array annotation, were made with this chain. A commercial user should read the UCSC terms first, or use the GRCh38 annotation, whose map needed no chain.

The Global Screening Array annotation also uses marker names, positions and alleles from the public manifest files of the chip, which Illumina publishes. Check the terms that Illumina gives with those files before you redistribute an annotation built from them.
