# linkdatagen annot from-manifest

This command builds an array annotation from an Illumina manifest CSV, on GRCh37 or GRCh38. Use it for a chip that the original LINKDATAGEN annotations do not cover. [Linkage from Illumina FinalReports](../../finalreport.md#chips-without-an-original-annotation-the-global-screening-array) describes the whole route for the Global Screening Array (GSA).

```sh
linkdatagen annot from-manifest sites/chr22.tsv.gz \
  --manifest GSA-24v3-0_A2.csv --map decode2019_avg_hg38.txt.gz \
  --panel-vcf panel/chr22.sites.bcf \
  --out gsa.chr22.tsv.gz --report gsa.counts.json
```

## Inputs

All inputs must be on the same genome build.

- `--manifest`: the manifest CSV that Illumina publishes for the chip. If your FinalReports come from several chip versions, give the manifest of each version.
- Sites tables, as for [`annot build`](build.md). The annotation covers only the chromosomes in these tables. A chip marker that is not in the tables has no frequency, so the command leaves it out.
- `--map`: a genetic map in Eagle format. `--male-map` and `--female-map` are optional.
- `--panel-vcf` (optional): the full panel, which removes unreliable sites.

With `--build GRCh37`, you must also give `--panel`, `--map-name` and `--frequencies`. These options describe the inputs in the header, and their defaults describe the GRCh38 inputs.

## The panel filter

`--panel-vcf`, `--min-span-af` and `--phase3-deletions` work as for [`annot build`](build.md#which-sites-are-dropped). Without `--panel-vcf`, the annotation keeps markers at sites where the panel shows an indel or a common deletion, and calls there are less reliable. The panel files are large, so this filter is optional.

## What is written

- `id` is the `Name` in the manifest, which a FinalReport gives in `SNP Name`.
- `rsid` is the same name if it is an rs ID, with or without a prefix, such as `rs123` or `GSA-rs123`. For other names, such as `rs123.1` or `exm123`, it is `NA`.
- `allele_a` and `allele_b` are the alleles on Illumina's Top strand, in alphabetical order.
- `ref` and `alt` are `NA`, because an array annotation has no reference allele.
- The frequencies are those of allele B, from the sites table record at the same position with the same alleles.
- `cm` is interpolated from the map.

The command writes the annotation to `<out>.part`, then writes the report, and gives the annotation its name last. If the report cannot be written, the annotation at `--out` is not replaced. A run that is killed can leave `<out>.part` or `<out>.part.part`, and the next run overwrites them.

The header names the manifests (`##manifest`) and their SHA-256 (`##manifest_sha256`). `linkdatagen run` copies both to `run.json`.

## Several manifests

If you give several manifests, the annotation holds the markers of all of them. A name must have the same chromosome, position and alleles in every manifest that holds it. If it does not, the command leaves the marker out, because a FinalReport does not show which place it means. A PLUS or MINUS probe has no Top alleles, so its two bases are compared with those of the same name in another manifest, up to the strand.

A sample that was typed on one version lacks the markers of the other versions. For such samples, use `linkdatagen run --finalreport --common-snps`, which keeps the markers that every typed sample reports. See [Linkage from Illumina FinalReports](../../finalreport.md#one-annotation-for-every-version).

## Markers that are left out

The command counts each probe once, for the first reason that applies. It prints the counts, and `--report` writes them as JSON.

- The name repeats in the manifest.
- The probe has no `GenomeBuild`, or its strand is `PLUS` or `MINUS`. A probe with no strand is counted with the SNPs that have no two different bases.
- The probe is an insertion or deletion, or does not have two different bases.
- The marker is not on chromosomes 1 to 22 or X, or has no position.
- The SNP is strand-ambiguous (A/T or C/G).
- The alleles do not agree with `TopGenomicSeq`, or the first Top allele is not A.
- The sites tables have no usable record for the marker, or the panel filter removes the site.

If any placed probe is on a build other than `--build`, the command stops.

## Markers at one position

A chip can hold one SNP under two names, such as `rs123` and `GSA-rs123`. The annotation keeps one name for each position and pair of alleles. It prefers the name that most of the given manifests hold, then a plain rs name, then the first name in alphabetical order.

The other names are not lost. The command writes them to the `aliases` column of the kept marker, sorted and joined by `;`, and the column is `NA` for a marker with no other name. `linkdatagen run --finalreport` reads a row under an alias name as a row of its marker, so a sample typed on another chip version still gives its call. The run counts these rows in `finalreport.rows_read_through_alias` (see [Outputs](../../outputs.md)). The command prints the number of alias names, and `--report` writes it as `union.alias_names`. An alias is lost with its marker when the marker gets no frequency or is left out for another reason.

The `--out` name must end in `.gz`, and a manifest file name must not contain a comma.

::: linkdatagen annot from-manifest
