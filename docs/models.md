# How to run the MERLIN scripts under your own model

`linkdatagen run` prepares data for MERLIN and writes scripts to run it. It does not choose a linkage model, and this page does not either. The page shows the mechanics of putting a model of your own choice into the generated files: where the numbers go, how to run several models, how to code affection status for an affected-only analysis, how to run a non-parametric analysis, and how to simulate under no linkage.

Every number in an example on this page is a placeholder. The examples exist so that you can see the file formats and the commands working on the simulated family from the [tutorial](tutorial.md). Replace each value with your own, and justify your own choices elsewhere.

The commands on this page are tested. A test runs the shell blocks marked `<!-- models: run -->` with MERLIN 1.1.2 on the simulated family, in order, in one bash shell. The blocks are bash, not zsh: they use bash arrays, because zsh does not split an unquoted variable into words. MERLIN matches option names and trait names without regard to case. It does not reject an option name that it does not know. It prints `Command line parameter --x is undefined`, ignores the option, runs the analysis without it, and exits with status 0. After every run, look in the output for the words "is undefined"; a misspelt option is easy to miss otherwise. The options are described in the [MERLIN reference](https://csg.sph.umich.edu/abecasis/merlin/reference.html), with the pages for [parametric analysis](https://csg.sph.umich.edu/abecasis/merlin/reference/parametric.html), [simulation](https://csg.sph.umich.edu/abecasis/merlin/reference/simulation.html) and the [linkage tutorial](https://csg.sph.umich.edu/abecasis/merlin/tour/linkage.html). Each section below links the pages for the options it uses.

## Start from the generated folder

The examples continue from the [tutorial](tutorial.md). They use chromosome 1 of the dominant simulated family, in the folder `run/merlin/` that `linkdatagen run` wrote. The tutorial's README line is a placeholder model that lets the first script run:

<!-- models: run -->
```sh
cd run/merlin
grep 'Rare_dominant$' README.txt > param.tbl
bash -e merlin_1_dominant.in > /dev/null
```

The script does three things in order. It runs MERLIN with `--error` (the [simulation tutorial](https://csg.sph.umich.edu/abecasis/merlin/tour/simulation.html) shows the option in use) to list unlikely genotypes in `merlin_1_dominant.err`. It runs `pedwipe` to set those genotypes to missing, and moves the files `wiped.dat` and `wiped.ped` over the originals. Then it runs the analysis with your `param.tbl`. After this step, `merlin_1_dominant.ped` and `merlin_1_dominant.dat` are the wiped files. The commands below read those two files and the `.freq` and `.map` files. They call `merlin` and nothing else.

Write the input files and the analysis options that the script uses into two bash arrays, so that the later commands are short. `INPUT` holds the `-d`, `-p`, `-f` and `-m` arguments of the last `merlin` line of `merlin_1_dominant.in`. `OPTIONS` keeps `--smallswap`, `--megabytes:9999`, `--founders` and `--grid 0.3` from that line. It leaves out `--ibd`, `--extended`, `--best`, `--pdf`, `--pairs`, `--exp`, `--model param.tbl`, `--tabulate` and `--prefix`, and each example adds the ones it needs:

<!-- models: run -->
```sh
INPUT=(-d merlin_1_dominant.dat -p merlin_1_dominant.ped -f merlin_1_dominant.freq -m merlin_1_dominant.map)
OPTIONS=(--smallswap --megabytes:9999 --founders --grid 0.3)
```

The options are listed in the [MERLIN reference](https://csg.sph.umich.edu/abecasis/merlin/reference.html). `--grid 0.3` makes MERLIN evaluate a position every 0.3 cM, as the `LABEL` column of the tables shows. `--founders`, `--smallswap` and `--megabytes` are the generated script's settings, and you can change any of them.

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

The table has the columns `CHR`, `POS`, `LABEL`, `MODEL`, `LOD`, `ALPHA` and `HLOD`. In this table `POS` is in Morgans, so a position of 0.0110 has the `LABEL` 1.100, which is in cM. MERLIN exits with status 0 even when it cannot read a line of the model file. It skips each line it cannot read. In the output, MERLIN indents the `Error:` line, and the line it rejected is the `Input:` line just before it, so `grep -B1 'Error:' model1.out` shows both. If it accepts no line, it writes no table. If it accepts some lines, it writes a table with only those models. The line `Table processed. N models recognized` in the output reports the result, as above. N counts the lines that start with the trait name. It does not count class lines (see the next section) or blank lines.

### Liability classes

A model can give different penetrances to different groups of people. In `param.tbl`, put `*` in the penetrance field of the first line. Then add one class line per class. MERLIN splits each line on whitespace. A class line has the condition in its first three tokens, written `NAME = VALUE`, and the penetrances for that class in the next token. The spaces around `=` are required: MERLIN reads `SEX=FEMALE` as one token and prints `Can't condition on 'SEX=FEMALE'`. MERLIN checks the conditions in order, and the last class line has `OTHERWISE` (or `ELSE`) in place of the three condition tokens. A model with class lines is still one model, so the example below reports `1 models recognized`. The [parametric reference](https://csg.sph.umich.edu/abecasis/merlin/reference/parametric.html) describes the format.

A condition can use the sex of the individual, which MERLIN already has from the pedigree:

<!-- models: run -->
```sh
printf 'disease\t0.01\t*\tsexmodel\n  SEX = FEMALE\t\t0.05,0.4,0.4\n  OTHERWISE\t\t0.05,0.5,0.5\n' > sexclasses.tbl
cat sexclasses.tbl
merlin "${INPUT[@]}" "${OPTIONS[@]}" --model sexclasses.tbl --tabulate --prefix sexclasses > sexclasses.out
grep 'models recognized' sexclasses.out
```

A condition can also use a covariate that you add to the data. A covariate is a column in the `.ped` file that is declared with a `C` line in the `.dat` file. The `C` line goes after the `A` (affection) line and before the `E` line, in the same order as the columns of the `.ped` file. The `E` line (`E  END-OF-DATA`) is written by `pedwipe`, so only the wiped `.dat` has one. The `awk` command below inserts the `C` line before the `E` line, and leaves a `.dat` file without an `E` line unchanged. This example adds a covariate called `liability`, with a placeholder value (1 or 2) for each person, to copies of the wiped files. Do not edit the originals:

<!-- models: run -->
```sh
awk '{ print $0, ($2 <= 7 ? 1 : 2) }' merlin_1_dominant.ped > covariate.ped
awk '/^ *E /{ print "C liability" } { print }' merlin_1_dominant.dat > covariate.dat
printf 'disease\t0.01\t*\tliabilitymodel\n  LIABILITY = 1\t\t0.05,0.4,0.4\n  OTHERWISE\t\t0.05,0.5,0.5\n' > liability.tbl
merlin -d covariate.dat -p covariate.ped -f merlin_1_dominant.freq -m merlin_1_dominant.map "${OPTIONS[@]}" --model liability.tbl --tabulate --prefix liability > liability.out
grep 'models recognized' liability.out
```

If MERLIN prints `Can't condition on` followed by a name, one of three things is true. The covariate in the condition is not in the `.dat` file, its name is spelt differently, or the spaces around `=` are missing. In the third case the name in the message includes the `=` and the value.

## Several models in one run

Put one model per line in a single file. MERLIN runs each line in turn and writes all of them to one table, with the label in the `MODEL` column:

<!-- models: run -->
```sh
printf 'disease\t0.01\t0.05,0.5,0.5\tmodel1\ndisease\t0.02\t0.05,0.05,0.5\tmodel2\ndisease\t0.005\t0.01,0.8,0.8\tmodel3\n' > models.tbl
merlin "${INPUT[@]}" "${OPTIONS[@]}" --model models.tbl --tabulate --prefix models > models.out
grep 'models recognized' models.out
cut -f4 models-parametric.tbl | sort -u
```

The last command lists the header `MODEL` and the label of every model that is in the table, so you can check that each of your labels is there. This command reads the wiped `.ped` and `.dat` files. A generated `.in` script, when it runs, runs the error check, then `pedwipe`, then its analysis.

The generated scripts run the error check in a folder of their own (`wipe_` followed by the script prefix) that holds no `param.tbl`. The reason is that MERLIN reads a file called `param.tbl` in its working folder whenever the file exists, even if the command line has no `--model`. Keep this in mind when you run MERLIN by hand in a folder that holds a `param.tbl`.

## Affected-only analysis

An affected-only analysis ignores the unaffected individuals' phenotypes. In a pedigree file, affection status `0` means unknown. To code the unaffected individuals as unknown, copy the `.ped` file and change every `1` in the affection column to `0`. In the generated per-chromosome files the affection status is the last column, after the genotypes. The `A` line in the `.dat` file comes after the markers, which tells you the same thing:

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

In MERLIN 1.1.2 the table name depends on `--reruns`. With `--reruns 2` or more, the replicate tables are named after the seed and the replicate number, `merlin-<seed>-<replicate>-parametric.tbl`, with the seed padded to 8 digits and the replicate to 5, and `--prefix` does not rename them. With `--reruns 1`, or with no `--reruns`, the table is `<prefix>-parametric.tbl`, the same name that a run on the real genotypes gets from the same `--prefix`. A single simulation that reuses the prefix of a real-data run therefore overwrites the real-data table. This example uses five replicates and seed 77, then prints the number of lines in each replicate's table next to the number in the table from the real genotypes:

<!-- models: run -->
```sh
merlin "${INPUT[@]}" "${OPTIONS[@]}" --model model1.tbl --simulate --reruns 5 -r 77 --tabulate > simulate.out
ls merlin-00000077-*-parametric.tbl
for table in model1-parametric.tbl merlin-00000077-*-parametric.tbl; do
  echo "$table" "$(wc -l < "$table")"
done
```

The first line of output is the real data, and the rest are the five replicates. Each table has the same number of lines, because the simulation keeps the markers and the grid.

Two limits are worth knowing. First, `--simulate` is documented as a simulation under no linkage, so it does not simulate data that carry a linked disease locus. MERLIN has a `--trait` option for simulating a quantitative trait that depends on a marker (see the [simulation reference](https://csg.sph.umich.edu/abecasis/merlin/reference/simulation.html)). It is not used here, because the simulated family has an affection status, and we did not run `--trait` on it. Second, the example uses five replicates, and you choose the number for your own purpose.

## Where the files go

The examples write their tables and output files next to the generated files in `run/merlin/`. The generated scripts replace the wiped `.ped` and `.dat` files of their own chromosome, so do not run a generated `.in` script and one of these commands on the same chromosome at the same moment.
