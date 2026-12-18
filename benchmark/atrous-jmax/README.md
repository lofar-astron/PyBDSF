# Automatic `jmax` and thin artefact islands (PR #524)

PR #524 bases the automatic number of wavelet scales (`atrous_jmax = 0`) on the
longest side of any island, instead of on the shorter side of the island with
the largest bounding box. These scripts measure what a single thin artefact
does to `jmax`, the running time and the fitted Gaussians. See `RESULTS.md` for
the results, as posted on the PR.

| File | Purpose |
| --- | --- |
| `run_comparison.sh <work dir> [base rev] [new rev] [repeats] [images]` | Runs everything below in order |
| `run_atrous.py <pkg> <fits> <out dir> [--jmax N] [--probe]` | Runs PyBDSF once; saves `jmax`, timings, islands and Gaussians |
| `make_images.py <fits> <probe dir> <out dir>` | Makes the images with and without a streak |
| `summarize.py <work dir>` | Prints the comparison |

The versions are compared without rebuilding, with `../setup_overlays.sh`. Only
`wavelet_atrous.py` is taken from the new revision. The default revisions are
those used for PR #524; its commits must be available locally:

```bash
git fetch origin pull/524/head
```

A full run takes about 40 minutes. A quick run, with only the cutout:

```bash
./run_comparison.sh /tmp/atrous-jmax 830e2aff cd677700 1 "cut_none cut_150"
```
