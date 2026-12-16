# linkdatagen annot from-manifest

Builds a version-2 array annotation from an Illumina Infinium manifest CSV, so that `linkdatagen run --finalreport` can use a chip that the original LINKDATAGEN annotations do not cover, on GRCh37 or GRCh38. [Linkage from Illumina FinalReports](../../finalreport.md#chips-without-an-original-annotation-the-global-screening-array) describes the whole route and the counts for the public Global Screening Array (GSA) manifest.

```sh
linkdatagen annot from-manifest sites/chr22.tsv.gz \
  --manifest GSA-24v3-0_A2.csv --map decode2019_avg_hg38.txt.gz \
  --panel-vcf panel/chr22.sites.bcf \
  --out gsa.chr22.tsv.gz --report gsa.counts.json
```

## Inputs

- One or more manifest CSVs of the chip, with `--manifest`, as Illumina publishes them (the CSV format files on the chip's product files page, one per build). Give the files for the build you want, because the positions in a file are those of its `GenomeBuild` column, and the command stops when that is not the `--build`. The command reads the `[Assay]` section and stops at `[Controls]`. Give the manifest of every chip version that your FinalReports may come from, and the annotation holds the union of their markers (see below).
- Sites tables of the same build, as `linkdatagen annot build` takes them: `chrom`, `pos`, `id`, `ref`, `alt`, then the ALT allele frequency of each population. The annotation covers the chromosomes that these tables cover, so one table gives a one-chromosome annotation, which is how to test a build on a small chromosome. A table that holds only common variants (the public GRCh38 tables keep a minor allele frequency of at least 0.05 in some continental group) leaves out the chip's rarer markers, which carry no frequency.
- An Eagle-format genetic map of the same build, with `--map`, and optionally sex-specific maps with `--male-map` and `--female-map`.
- Optionally, the full panel as sites-only VCF or BCF files, with `--panel-vcf` (repeatable), `--min-span-af` for the lowest allele frequency of a deletion that counts, and `--phase3-deletions` for a phase 3 panel. See the next section.

## The panel filter

The public GRCh38 sites tables hold only biallelic SNVs, so a site that shares its position with a panel indel or structural variant, or that lies inside a common deletion, looks clean in them. A genotype call at such a site is unreliable for the same reason as in a sequencing run. `linkdatagen annot build` removes these sites when it is given the full panel with `--panel-vcf`, and `annot from-manifest` does the same with the same rules and the same option names (see [`annot build`](build.md) for the rules). A marker whose site is removed gets no frequency and is left out, and is counted as `panel_conflict` on the terminal and in the `--report` file. The header gains the same `##panel_filter` line that `annot build` writes.

`--panel-vcf` is optional, as it is for `annot build`, because the panel files are large and not every user has them. Without it the annotation is built from the sites tables alone, and the header has no `##panel_filter` line. For the GRCh38 1000 Genomes 30x panel, give the genotype-free panel copies that the sites tables come with. The annotation then has fewer markers at sites that the panel marks as unreliable, which matters most for the chip's markers inside common deletions.

`--phase3-deletions` has the same meaning as for [`annot build`](build.md) and is off by default. Give it with a 1000 Genomes phase 3 panel, which is the usual panel for a GRCh37 annotation, so that a `<CN0>` or `<DEL>` allele counts as a deletion whatever the record's `SVTYPE`, and a deletion with no `END` ends at `POS` plus the absolute `SVLEN`. Without the option a `<DEL>` allele or a `<CN0>` allele in an `SVTYPE=DEL` record is already a deletion and its markers are dropped, and only the markers inside the extra deletions that the option adds are kept. The `SVLEN` fallback needs `END` or a per-ALT `SVLEN`: in a multi-ALT record a single `SVLEN` is ignored. It needs at least one `--panel-vcf`, and the command stops if there is none. When it is on, the `##panel_filter` header line ends in `; phase3_deletions`. The `--report` file records marker counts only, not the panel settings.

## What is written

- `id` is the manifest `Name`, because that is the name a GenomeStudio FinalReport reports in `SNP Name`. `rsid` equals `id` for a name that is `rs` and digits (`rs123`) or has an rs ID behind a prefix such as `GSA-rs123` or `ilmnseq-rs123-AG`, and is `NA` for every other name (`rs123.1`, `exm123`, `kgp123`, `1:103380393`). It is the whole name and not the rs ID inside it, because a chip can hold both `rs123` and `GSA-rs123` as separate markers, and the inner ID would then repeat in `plink.map` and differ from the name in the MERLIN files. So every output names a marker by its manifest `Name`, the name a FinalReport uses. `linkdatagen run` prints `rsid` in `plink.map` and the marker `id` elsewhere, and falls back to the `id` where there is no `rsid`.
- `allele_a` and `allele_b` are the Top-strand alleles, in alphabetical order. A probe whose `IlmnStrand` is `TOP` has the alleles of its `SNP` column, and a `BOT` probe has their complements. The bracket in `TopGenomicSeq` has the Top alleles too, and a SNP where it disagrees is left out and counted. The Top alleles of an A/C or A/G SNP always have A first, and the command leaves out any SNP that breaks this, since a FinalReport call could not match it.
- `ref` and `alt` are `NA`, as for every array annotation.
- Frequencies are those of Top allele B at the site with the same chromosome and position. A site's `ref` and `alt` are on the forward strand, so they equal the Top alleles or their complement. The command compares the allele sets, which does not need the manifest's `RefStrand`. A marker whose site has other alleles, or whose position holds no site, or several records (a multiallelic site), gets no frequency, and the command leaves it out. The run needs a frequency in the chosen population.
- `cm` is interpolated from the map, as in `linkdatagen annot build`.
- Markers are ordered by chromosome and position. The header adds `##manifest` (the file names, separated by commas) and `##manifest_sha256` (their checksums in the same order), and `linkdatagen run` copies both into `annotation` in `run.json`.

## Several manifests

With more than one `--manifest`, such as the versions of one chip, each manifest is read and filtered on its own, and the markers are then combined by name. A name that has the same chromosome, position and Top alleles in every manifest that holds it is one marker. A name that differs in any of these, or that is a SNV in one manifest and an insertion or deletion in another, is left out and counted, since a FinalReport could not say which place it means. The Top alleles are compared only where both probes have them, because a `PLUS` or `MINUS` strand probe has none. A name that any manifest repeats is left out too, and counted on its own line (`union.repeated_names`). The comparison uses every probe of every manifest, before any probe is left out for the reasons below, so a name that one manifest places on chromosome 1 and another on Y, `XY` or chromosome 0 is left out too, although the second manifest would not have kept it. The terminal shows the number of markers that were kept by one manifest, by two and so on, counted before the shared-position reduction and the frequency join, so the total can exceed the markers written (`union.in_manifests` in the `--report` file); a manifest that holds a name but left its probe out, for an unsupported strand say, does not count there. The name kept at a shared position (see below) is chosen by how many manifests hold the name in any probe. A sample typed on one version then lacks the markers of the other versions, and `linkdatagen run --finalreport --common-snps` keeps the markers that every typed sample reports (see [Linkage from Illumina FinalReports](../../finalreport.md#one-annotation-for-every-version)). The `--report` file holds the counts of each manifest and of the union.

## Markers that are left out

Each probe is counted once, for the first reason below that applies. The terminal shows the counts, and `--report` writes them as JSON.

- A repeated `Name`, which a FinalReport could not tell apart. This is checked over every probe, before any other reason.
- A probe whose `GenomeBuild` is empty, counted as `no_genome_build`. The build is decided from the probes that are placed on a chromosome (`Chr` is not 0) and have a `GenomeBuild`. The command stops when any of them is on another build than `--build`, or when none has a `GenomeBuild`. Probes with `Chr` 0 are not checked for the build and are left out below as unplaced.
- A SNV whose `IlmnStrand` is `PLUS` or `MINUS` (a few probes of the v4.0 manifest), counted as `unsupported_strand`, because only `TOP` and `BOT` give the Top alleles.
- An insertion or deletion (`[I/D]` or `[D/I]`), or any other probe without two different bases.
- A chromosome other than 1 to 22 and X, such as Y, MT, the pseudoautosomal `XY` and unplaced probes (`0`), or a position of 0. `linkdatagen run` ignores these chromosomes or drops them in any case.
- A strand-ambiguous SNP, A/T or C/G. `run` drops these, and the Top strand does not say which strand a frequency belongs to.
- Disagreement between the Top alleles and `TopGenomicSeq`, and a first Top allele that is not A.
- A chromosome that the sites tables do not cover, a site that conflicts with the full panel (only with `--panel-vcf`), no site at the position, several site records at the position (counted as `multiallelic_site`, and none is used), a site with other alleles, or a site with no frequency.

The terminal also shows the counts over every probe: names by kind (`rs123`, `GSA-rs123`, `rs123.1`, `exm123`, `kgp123`, `1:103380393` and others), insertions and deletions, strand-ambiguous SNPs, repeated names, and, over the kept markers (SNVs on chromosomes 1 to 22 and X with two different bases, as counted before the frequency join), the markers that share a chromosome and position with another kept marker.

## Markers at one position

A chip can hold one SNP under two names, such as `rs123` and `GSA-rs123`, or as a second `_ilmndup` probe, and the run would treat the copies as independent markers at one position (with `--binsize 0` both would go into the MERLIN files). The annotation therefore keeps one marker for each chromosome, position and pair of Top alleles. The kept name is, in this order, the name that the most of the given manifests hold (in any probe, kept or not), then a plain `rs123` name, and then the first name in alphabetical order. A site keeps one name only. Markers at one position with different alleles are all kept. The terminal and the `--report` file (`union.reduced_markers`) count the markers left out this way.

The FinalReport reader matches rows by name, so a FinalReport that reports only the name that was left out loses that marker, as it loses any name that the annotation lacks. For the public GSA manifests v1.0 to v4.0 together, 36,393 names are left out on GRCh38 and 36,669 on GRCh37. A name is left out only where another name of the same SNP is kept, so a chip version that reports the kept name loses nothing, but one that reports another name does. Measured on the four public manifests before the frequency and map filters, a family typed on one version loses this share of that version's markers when it uses the file built from all four, against a file built from that version alone (GRCh38): v1.0 0.08 percent, v2.0 0.14, v3.0 1.2 and v4.0 3.0 (GRCh37 the same to 0.05 points). A file built from only the manifest of the version that a family was typed on keeps every marker of that version, so build one file per version when the families come from one version each, and one union file when they come from several.

The `--panel`, `--map-name` and `--frequencies` header descriptions default to the GRCh38 inputs (the 1000 Genomes 30x panel, the deCODE 2019 map and the 1000 Genomes 30x frequencies). With `--build GRCh37` you must give all three, so that the header does not describe the wrong inputs.

The command refuses an `--out` that does not end in `.gz`, and a manifest file name that contains a comma, because the header joins the names with commas.

::: linkdatagen annot from-manifest
