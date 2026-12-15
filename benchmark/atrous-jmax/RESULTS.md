# Benchmark for finding 3: effect of a thin artefact island

**Conclusion:** a single thin streak can indeed raise `jmax` a lot. This is expensive on a small, compact field (about 5x slower), but modest on the full image (10-18% slower, including the case without a streak). Master has the opposite problem: there, the streak can *lower* `jmax`. I think the new behaviour is acceptable, and I no longer see finding 3 as a blocker.

## Setup

- Master (`830e2aff`) against the same code with this PR's `wavelet_atrous.py`.
- Image: `NGC6048_9-MFS-image.fits` (5762x5762), and a 1500x1500 cutout of it that contains only compact islands (longest side 20 pixels).
- Artificial streak: horizontal, Gaussian cross-section with a FWHM of 3 pixels, peak 10 times the local rms. The detected islands are 7 pixels wide.
- Parameters as in `benchmark/run_pybdsf.py`, but with `atrous_jmax = 0` and without writing output files.
- Times are the median of 3 runs; numpy 2.5.5, i7-12700. The number of sources and Gaussians was the same in all 3 runs.

## Results

| Image | Streak | `jmax` master | `jmax` PR | Total time master | Total time PR | Gaussians master | Gaussians PR |
|---|---|---|---|---|---|---|---|
| Cutout | none | 5 | 5 | 3.8 s | 3.8 s | 112 | 112 |
| Cutout | 150 px | 3 | 8 | 6.2 s | 32.1 s | 114 | 119 |
| Full | none | 6 | 8 | 104.8 s | 115.2 s | 1524 | 1525 |
| Full | 300 px | 6 | 9 | 114.2 s | 128.2 s | 1528 | 1529 |
| Full | 600 px | 6 | 10 | 108.0 s | 127.2 s | 1532 | 1533 |

## Observations

- **Full image without a streak:** `jmax` goes from 6 to 8 because of a real 53x248 pixel island, which is the case this PR is meant for. It adds one Gaussian (0.058 Jy, at scale 7).
- **Full image with a streak:** the extra scales 8-10 only cost time; no Gaussians are fitted there.
- **Cutout with a streak, master:** the streak has the largest bounding-box area, so master uses its 7-pixel side. `jmax` drops from 5 to 3, and the Gaussian at scale 4 is lost. The PR fixes this.
- **Cutout with a streak, PR:** four Gaussians are added at scale 6, 108-185 pixels long, with 0.169 Jy in total (3.4% of the total flux). As a control I ran the cutout *without* the streak at a fixed `atrous_jmax = 8`. Three of the four (0.152 Jy) appear there too, so they come from using more scales. Only one (0.017 Jy) is caused by the streak itself. I did not check whether those three are real emission.

## Suggestion

I suggested earlier to skip islands with few active pixels. That would not work here: the 150-pixel streak has 483 pixels, more than any real island in the cutout (at most 340 pixels in its bounding box). A cut on elongation would also remove the real sources this PR is for. The existing log message names the island that sets `jmax`, and users can set `atrous_jmax` themselves, so I would leave the selection as it is.

The cap from finding 2, `min_size = min(max_isl_dim * 4.0, min(resid.shape))`, is still needed. It does not change any of the results above.

*Limitation:* this is one image with one type of artificial streak. Real artefacts may behave differently.
