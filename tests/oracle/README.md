# Perl oracle

Files used to run the Perl LINKDATAGEN as a reference. See `docs/testing.md` for how to use them.

| File | Purpose |
| --- | --- |
| `Containerfile` | Oracle image: Perl 5.36 with r997, r997-tiebreak, main and devel, and MERLIN 1.1.2 built by `scripts/build_merlin.sh`. The image is built locally and in CI and never pushed. |
| `r997-tiebreak.patch` | Makes r997's two hash-order-dependent sorts deterministic. |
| `datasets.toml` | Public test data and annotations, with SHA-256 checksums. |
| `scenarios.toml` | Command lines run through the oracle. |
| `edge/` | Tiny synthetic Illumina inputs for edge cases (empty files, one sample, CRLF, gz and bz2, duplicates), made by `edge/generate.py`. |
| `pedigrees/` | Reconstructed pedigrees for the Smith et al. (2011) families. |
| `golden.json` | Output checksums, timing and memory from the `r997-tiebreak` seed-0 run. |

## Build and use

`uv run scripts/oracle.py build` builds the image with podman (a plain `podman build` fails, because the Containerfile needs the `scripts` context). The build gives the Containerfile the repository's `scripts/` folder as the named context `scripts`, so that the image can run `scripts/build_merlin.sh` and check the MERLIN tarball against its SHA-256. MERLIN may not be redistributed, so never push the image. Give `--platform linux/amd64` or `--platform linux/arm64` to choose the platform. Without it podman uses the platform of the machine, but it reuses a base image that it already holds for another platform.

`uv run scripts/oracle.py run` writes the Perl outputs to the cache. `uv run scripts/oracle.py lod` is the LOD tier: it runs MERLIN in the image on the r997 and `linkdatagen` outputs of families A and T of Smith et al. (2011) and checks that the MERLIN inputs are identical on every chromosome, X included, and that the LOD tables agree (MINX scores X). `--tag` names an image built with `build --tag`. The port runs with r997's last-bin rule for this. `tests/test_oracle_lod.py` runs the tier for family A and skips when podman, the image or the cached runs are missing. The oracle workflow caches the image as a tarball, keyed on the files that build it, so that MERLIN is downloaded only when they change, and runs the tier on every run.
