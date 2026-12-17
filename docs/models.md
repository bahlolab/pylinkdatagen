# How to run the MERLIN scripts under your own model

`linkdatagen run` prepares data for MERLIN and writes the scripts that run it. It does not choose a linkage model, and this page does not recommend one. This page shows how to put your own model into the generated files. It covers several models in one run, affected-only analysis, non-parametric analysis, and simulation under no linkage.

Every number in the examples is a placeholder. Replace each value with your own, and justify your choices.

An automated test runs the commands on this page with MERLIN 1.1.2 on the simulated family from the [tutorial](tutorial.md). Run them in bash, not zsh, because they use bash arrays. The [MERLIN reference](https://csg.sph.umich.edu/abecasis/merlin/reference.html) describes every option.

!!! warning "MERLIN ignores options that it does not know"
    If you misspell an option, MERLIN prints `Command line parameter --x is undefined`, runs without the option, and exits with status 0. After every run, search the output for "is undefined".

## Start from the generated folder

The examples continue from the [tutorial](tutorial.md). They use chromosome 1 of the dominant simulated family, in the folder `run/merlin/` that `linkdatagen run` wrote. The tutorial's README line is a placeholder model that lets the first script run:

<!-- models: run -->
```sh
cd run/merlin
grep 'Rare_dominant$' README.txt > param.tbl
bash -e merlin_1_dominant.in > /dev/null
```

The script does these steps in order:

1. It runs MERLIN with `--error`, which lists unlikely genotypes in `merlin_1_dominant.err`.
2. It runs `pedwipe`, which sets those genotypes to missing, and replaces the original `.ped` and `.dat` files with the wiped ones.
3. It runs the analysis with your `param.tbl`.

The commands below read the wiped `.ped` and `.dat` files, and the `.freq` and `.map` files.

To keep the later commands short, put the input files and the common options into two bash arrays. Both come from the last `merlin` line of `merlin_1_dominant.in`. Each example adds the other options that it needs.

<!-- models: run -->
```sh
INPUT=(-d merlin_1_dominant.dat -p merlin_1_dominant.ped -f merlin_1_dominant.freq -m merlin_1_dominant.map)
OPTIONS=(--smallswap --megabytes:9999 --founders --grid 0.3)
```

`--grid 0.3` makes MERLIN calculate a LOD every 0.3 cM. The other options are the defaults of the generated script, and you can change them.

## The `param.tbl` format

[`--model`](https://csg.sph.umich.edu/abecasis/merlin/reference/parametric.html) reads a parametric model from a text file. The generated scripts call it `param.tbl`. Each model is one line with four fields separated by tabs or spaces:

1. The trait name. It must match the affection trait in the `.dat` file. In the per-chromosome files it is `disease`, and MERLIN ignores case.
2. The disease allele frequency.
3. The penetrances for 0, 1 and 2 copies of the disease allele, as three numbers separated by commas with no spaces.
4. A label for the model. It appears in the `MODEL` column of the output.

This example writes one line with placeholder values, and runs the analysis on it. The `--tabulate` option writes the LOD table, and `--prefix` names the output files:

<!-- models: run -->
```sh
printf 'disease\t0.01\t0.05,0.5,0.5\tmodel1\n' > model1.tbl
merlin "${INPUT[@]}" "${OPTIONS[@]}" --model model1.tbl --tabulate --prefix model1 > model1.out
grep 'models recognized' model1.out
head -3 model1-parametric.tbl
```

The table has the columns `CHR`, `POS`, `LABEL`, `MODEL`, `LOD`, `ALPHA` and `HLOD`. `POS` is in Morgans and `LABEL` is in cM, so a `POS` of 0.0110 has the `LABEL` 1.100.

If MERLIN cannot read a line of the model file, it skips the line and still exits with status 0. Make sure that the number in `Table processed. N models recognized` is the number of models that you wrote. To see the rejected lines, run `grep -B1 'Error:' model1.out`. If MERLIN accepts no line, it writes no table.

### Liability classes

A model can give different penetrances to different groups of people, called liability classes. Write the model in `param.tbl` as follows:

- In the first line, put `*` in the penetrance field.
- Below it, add one line per class, with a condition such as `SEX = FEMALE` and then the penetrances. The spaces around `=` are required.
- In the last class line, write `OTHERWISE` (or `ELSE`) in place of the condition.

MERLIN uses the first condition that is true for a person. A model with class lines counts as one model, so this example reports `1 models recognized`. The [parametric reference](https://csg.sph.umich.edu/abecasis/merlin/reference/parametric.html) describes the format.

A condition can use the sex of the individual, which MERLIN already has from the pedigree:

<!-- models: run -->
```sh
printf 'disease\t0.01\t*\tsexmodel\n  SEX = FEMALE\t\t0.05,0.4,0.4\n  OTHERWISE\t\t0.05,0.5,0.5\n' > sexclasses.tbl
cat sexclasses.tbl
merlin "${INPUT[@]}" "${OPTIONS[@]}" --model sexclasses.tbl --tabulate --prefix sexclasses > sexclasses.out
grep 'models recognized' sexclasses.out
```

A condition can also use a covariate, which is an extra column in the `.ped` file. Declare it with a `C` line in the `.dat` file, after the `A` line and before the `E` line. This example adds a covariate called `liability`, with a placeholder value of 1 or 2 for each person. It writes new files, so the originals do not change.

<!-- models: run -->
```sh
awk '{ print $0, ($2 <= 7 ? 1 : 2) }' merlin_1_dominant.ped > covariate.ped
awk '/^ *E /{ print "C liability" } { print }' merlin_1_dominant.dat > covariate.dat
printf 'disease\t0.01\t*\tliabilitymodel\n  LIABILITY = 1\t\t0.05,0.4,0.4\n  OTHERWISE\t\t0.05,0.5,0.5\n' > liability.tbl
merlin -d covariate.dat -p covariate.ped -f merlin_1_dominant.freq -m merlin_1_dominant.map "${OPTIONS[@]}" --model liability.tbl --tabulate --prefix liability > liability.out
grep 'models recognized' liability.out
```

If MERLIN prints `Can't condition on` and a name, look for one of these causes:

- The covariate is not in the `.dat` file.
- The name in the condition has a different spelling.
- The spaces around `=` are missing. In this case, the name in the message includes the `=` and the value.

## Several models in one run

Put one model per line in a single file. MERLIN runs each line in turn and writes all of them to one table, with the label in the `MODEL` column:

<!-- models: run -->
```sh
printf 'disease\t0.01\t0.05,0.5,0.5\tmodel1\ndisease\t0.02\t0.05,0.05,0.5\tmodel2\ndisease\t0.005\t0.01,0.8,0.8\tmodel3\n' > models.tbl
merlin "${INPUT[@]}" "${OPTIONS[@]}" --model models.tbl --tabulate --prefix models > models.out
grep 'models recognized' models.out
cut -f4 models-parametric.tbl | sort -u
```

The last command prints the header `MODEL` and the label of each model in the table. Make sure that all your labels are there.

If a file called `param.tbl` is in the working folder, MERLIN reads it even without `--model`. The generated scripts run the error check in a separate folder for this reason. Remember this when you run MERLIN by hand.

## Affected-only analysis

An affected-only analysis ignores the phenotypes of unaffected people. To do this, copy the `.ped` file and change each affection status of `1` (unaffected) to `0` (unknown). In the per-chromosome files, the affection status is the last column.

<!-- models: run -->
```sh
awk '{ if ($NF == 1) $NF = 0; print }' merlin_1_dominant.ped > affected_only.ped
awk '{ print $NF }' affected_only.ped | sort | uniq -c
merlin -d merlin_1_dominant.dat -p affected_only.ped -f merlin_1_dominant.freq -m merlin_1_dominant.map "${OPTIONS[@]}" --model model1.tbl --tabulate --prefix affected_only > affected_only.out
grep 'models recognized' affected_only.out
```

The genotypes are unchanged. Only the phenotype of the unaffected individuals becomes unknown. The `.dat` and `.freq` files are the same, so the copy needs only a new `.ped` name on the command line. Keep the original `.ped` so that you can run other analyses on it.

## Non-parametric analysis

The generated scripts already ask for non-parametric statistics. They pass [`--pairs`](https://csg.sph.umich.edu/abecasis/merlin/tour/linkage.html) (the Whittemore and Halpern NPL pairs statistic) and `--exp`, which adds the exponential model of the Kong and Cox test beside the linear one. [`--npl`](https://csg.sph.umich.edu/abecasis/merlin/tour/linkage.html) asks for the NPL all statistic. With `--tabulate`, MERLIN writes these to `<prefix>-nonparametric.tbl`, so the script's run has already written `merlin_1_dominant-nonparametric.tbl`.

To run the non-parametric analysis alone, leave out `--model` and make sure that no `param.tbl` is in the folder where MERLIN runs, because MERLIN would run the parametric analysis as well. The simplest way is a separate folder:

<!-- models: run -->
```sh
mkdir -p nonparametric
cp merlin_1_dominant.dat merlin_1_dominant.ped merlin_1_dominant.freq merlin_1_dominant.map nonparametric/
cd nonparametric
merlin "${INPUT[@]}" "${OPTIONS[@]}" --npl --pairs --exp --tabulate --prefix np > np.out
ls
head -4 np-nonparametric.tbl
cd ..
```

In this table `POS` is in cM, unlike the parametric table. The table has the columns `CHR`, `POS`, `LABEL`, `ANALYSIS`, `ZSCORE`, `DELTA`, `LOD`, `PVALUE`, `ExDELTA`, `ExLOD` and `PVALUE`. Each analysis starts with two rows that have `na` for the chromosome and position. They give the smallest and largest scores that the data allow for that analysis. The `ANALYSIS` column gives the trait and the analysis: `disease [ALL]` for `--npl` and `disease [Pairs]` for `--pairs`. With `--exp`, the table has `ExDELTA`, `ExLOD` and a second `PVALUE` column for the exponential model. A run like this one writes no parametric table, so there is no `np-parametric.tbl` in the folder.

## Simulation under no linkage

[`--simulate`](https://csg.sph.umich.edu/abecasis/merlin/reference/simulation.html) replaces the genotypes with gene-dropping simulations. MERLIN draws founder genotypes from the allele frequencies, passes them down the pedigree using the map, and keeps the phenotypes, the pedigree structure, the marker spacing and the pattern of missing genotypes. The simulated genotypes carry no information about the trait. Run with a model, the simulation therefore shows what the LOD tables look like for this family, these markers and this model when there is no linkage. [`--reruns`](https://csg.sph.umich.edu/abecasis/merlin/tour/simulation.html) repeats the simulation, and `-r` sets the random seed. A different seed gives different replicates.

With `--reruns 2` or more, MERLIN names each table `merlin-<seed>-<replicate>-parametric.tbl` and ignores `--prefix`. The seed has 8 digits and the replicate has 5.

!!! warning "A single simulation can overwrite your real results"
    With `--reruns 1`, or without `--reruns`, the table is `<prefix>-parametric.tbl`. If you use the prefix of a real run, MERLIN replaces the real table.

This example uses five replicates and seed 77, then prints the number of lines in each replicate's table next to the number in the table from the real genotypes:

<!-- models: run -->
```sh
merlin "${INPUT[@]}" "${OPTIONS[@]}" --model model1.tbl --simulate --reruns 5 -r 77 --tabulate > simulate.out
ls merlin-00000077-*-parametric.tbl
for table in model1-parametric.tbl merlin-00000077-*-parametric.tbl; do
  echo "$table" "$(wc -l < "$table")"
done
```

The first line of output is the real data, and the rest are the five replicates. Each table has the same number of lines, because the simulation keeps the markers and the grid.

`--simulate` does not simulate a linked disease locus. The five replicates are only an example, so choose a number that fits your purpose.

## Where the files go

The examples write their tables and output files next to the generated files in `run/merlin/`. The generated scripts replace the wiped `.ped` and `.dat` files of their own chromosome, so do not run a generated `.in` script and one of these commands on the same chromosome at the same moment.
