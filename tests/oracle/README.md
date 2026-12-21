# Perl oracle

Files used to run the Perl LINKDATAGEN as a reference. See `docs/testing.md` for how to use them.

| File | Purpose |
| --- | --- |
| `Containerfile` | Oracle image: Perl 5.36 with r997, r997-tiebreak, main and devel. |
| `r997-tiebreak.patch` | Makes r997's two hash-order-dependent sorts deterministic. |
| `datasets.toml` | Public test data and annotations, with SHA-256 checksums. |
| `scenarios.toml` | Command lines run through the oracle. |
| `edge/` | Tiny synthetic Illumina inputs for edge cases (empty files, one sample, CRLF, gz and bz2, duplicates), made by `edge/generate.py`. |
| `pedigrees/` | Reconstructed pedigrees for the Smith et al. (2011) families. |
| `golden.json` | Output checksums, timing and memory from the `r997-tiebreak` seed-0 run. |
