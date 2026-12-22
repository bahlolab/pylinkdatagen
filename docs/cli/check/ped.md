# linkdatagen check ped

The command reads the pedigree with the checks of `run`: six columns on every line, affection codes 0, 1 or 2, valid parents, no repeated individual and no loop. It prints the number of individuals, families and founders, and the counts of sex and affection codes. If the file name could not be used for MERLIN files, it prints a note, because that matters only for MERLIN output. It does not compare the pedigree with any genotype file.

::: linkdatagen check ped
