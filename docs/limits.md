# Known limits

This page lists what the tool does not do or has not measured, and what each limit can do to a LOD score. A limit that is not on this page is not known to be absent. The numbers come from committed pages, and each says which one.

## Linkage disequilibrium between the selected markers is not measured

Linkage disequilibrium (LD) is the correlation of alleles at nearby markers in the population. The run keeps one marker per genetic-map bin, chooses the most heterozygous one, and applies a minimum distance between selected markers (see [Differences from the Perl](divergences.md) for the details that follow r997). Nothing in the run or in the tests measures LD between the selected markers (issue [#77](https://github.com/bahlolab/pylinkdatagen/issues/77)).

Multipoint linkage analysis assumes that markers are independent in the founders. When founders are not genotyped, MERLIN takes their haplotypes from the allele frequencies, and LD that it does not model can raise LOD scores or create false peaks. How large the effect is for these markers has not been measured.

## Unlikely genotypes in the 1000 Genomes families are not explained

MERLIN's error check lists unlikely genotypes in the 1000 Genomes families that the tests use, and the cause is not known (issue [#79](https://github.com/bahlolab/pylinkdatagen/issues/79)). The committed pages do not give the counts.

The generated `.in` scripts run `merlin --error` (`minx --error` on X), then `pedwipe`, which sets every genotype on the `.err` list to missing, and then the analysis (`src/pylinkdatagen/writers/merlin.py`). The wiped genotypes therefore do not enter the LOD score, but a true genotype that MERLIN wrongly flags is lost too. A genotype error that MERLIN does not flag stays in. At the true locus, an error can lower a parametric LOD score. Under a fully penetrant model, one wrong genotype that looks like a recombinant can lower the score at the true locus, and in the worst case it can exclude the locus. [MERLIN reports unlikely genotypes](troubleshooting.md#merlin-reports-unlikely-genotypes) says how to look into them.

## The LOD curves differ between builds outside the peaks

On the Smith et al. (2011) families, the maximum LOD from hg19 (r997) and from GRCh38 (the port) agreed to 0.001 on the annotation of the first run, and the peak intervals overlapped with a Jaccard index of 0.92 (A), 0.97 (T) and 0.93 (M). After the panel filter changed the annotation (the one in the releases), the rerun gave maximum LODs of 1.204 against 1.203 (A), 1.504 against 1.504 (T) and 0.301 against 0.301 (M), and Jaccard indices of 0.919 (A), 0.911 (T) and 0.928 (M). For T, the chromosome 7 peak at 1 to 4 Mb became narrower on GRCh38 (1.427 against 1.487 on hg19). Both runs are in [LOD scores across builds](testing.md#lod-scores-across-builds). The curves differ outside the peaks, and the cause is not known (issue [#39](https://github.com/bahlolab/pylinkdatagen/issues/39)). The marker panel, the genetic map and the lift of the calls all differ between the two sides, and no test has separated their effects. A different build can therefore move a weak peak or change its width. Treat a LOD that is not at a pedigree's maximum with caution, and check a result that matters on the build that the data came from.

## A run with a release annotation needs a job with 64 GB of memory

The run reads the whole annotation of about 10.7 million sites before it reads any genotype. A trio run of chip-density data (390,453 records) with the GRCh37 release annotation stopped at a limit of 32 GB and finished with 64 GB (see [PLINK data](plink.md) and `CHANGELOG.md`). The true peak between the two is not measured (issue [#171](https://github.com/bahlolab/pylinkdatagen/issues/171)). Run it as a batch job with 64 GB. This limit does not change a LOD score.

## The X pseudoautosomal regions are dropped

The run drops every marker in the two X pseudoautosomal regions (issue [#7](https://github.com/bahlolab/pylinkdatagen/issues/7)). A disease locus inside one cannot be found, and the ends of X give no linkage evidence. See [the section on this limit](wgs.md#known-limitation-the-x-pseudoautosomal-regions-are-dropped) for the coordinates and the reason.

## Other limits

[Credits and AI use](credits.md#validation-status) states these in full: the hg19 checks use few data sources and reconstructed pedigrees, the public test families are small, and T2T-CHM13 and a direct PLINK 1 and PLINK 2 reader are not implemented. [Getting r997 results](r997.md) lists the r997 options and output formats that the port does not have.
