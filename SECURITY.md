# Security

## Supported versions

Only the newest release gets security fixes.

## Report a vulnerability

Do not open a public issue for a vulnerability. Report it in private on GitHub: open the Security tab of the repository and select "Report a vulnerability". The report is visible only to the maintainers.

Include the version (`linkdatagen --version`), the command, and the smallest input that shows the problem. Use only public or synthetic data in a report. Never attach genotypes, sample names or other data of real people.

The maintainers tell you when a fix is released, and they credit you in the changelog if you agree.

## Scope

`linkdatagen` reads local files and writes local files. It does not open network connections. The helper scripts under `scripts/` download public data. The scripts that `linkdatagen run` writes for MERLIN remove and move files by name. A run that writes MERLIN output therefore accepts a pedigree file only when its name without the extension is made of ASCII letters, digits, `.`, `_` and `-`.
