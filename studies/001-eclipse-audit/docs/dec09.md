# A December 9 dip near TIC 761405666

[Study 001](../README.md) / [Original timing analysis](targets.md#tic-761405666) / [Flux measurements](../results/dec09-flux.csv) / [Analysis code](../analysis/dec09.py)

**The light around TIC 761405666 fell at the time expected from the 19.005155-day orbit.** Both ways of measuring the light show the dip. Several stars share these pixels, so this observation alone cannot identify the star that dimmed.

The December 9, 2026 primary eclipse was a retrospective test on TESS measurements outside the [original fit](../evidence/targets/761405666/used.csv). The check used the same telescope as some of the earlier observations. The separate [December 21 forecast](../results/next-eclipses.csv) concerns the other eclipse in the orbit. This archive snapshot ends on December 15.

![Half-hour mean flux around the fixed time and a map of dimming overlaid with Gaia positions](../figures/dec09.png)

## What changed in brightness?

The original [joint fit](../evidence/targets/761405666/fits.csv) sets the center at BTJD 4384.397146, using cycle 114 and the original approximate 0.0008-day time conversion. We kept the center fixed. All 49 exposures in the central 3.21 hours and all 30 exposures on each side, three to five hours from center, have zero quality flags. Both reductions place the central mean below each of the two comparison means.

| Reduction | Mean flux loss (electrons/s) | Unflagged comparison windows at least as deep | Including stray-light warnings |
|---|---:|---:|---:|
| Corrected using surrounding pixels | 2.46 | 0 of 3,128 | 42 of 4,767 |
| Simple aperture weighting | 2.15 | 28 of 3,128 | 86 of 4,767 |

The two reductions use the same exposures. Both subtract the sky, weight pixels near the target, and remove slow trends within each continuous observing block. The corrected series also subtracts a pattern learned from outer pixels outside the expected eclipses. The figure shows half-hour averages. The numerical test clips extreme values before comparing means.

The [control windows](../results/dec09-controls.csv) advance in five-minute steps and overlap heavily. Their counts describe how unusual the dip looks in these data. They cannot be read as independent trials or a false-alarm probability. The broader sample admits quality flag 2048, which changes the comparison distribution.

## How sensitive is the result?

- **Choice of baseline.** Shifting the two-hour comparison intervals outward in half-hour steps from 3-5 to 5-7 hours keeps both sides brighter than the core in all [five tests](../results/dec09-baselines.csv). The corrected loss ranges from 1.39 to 2.46 electrons/s. The simple estimate ranges from 1.05 to 2.20. The direction is consistent, but the size depends on the baseline.
- **Nearby stars.** The four pixels surrounding the target all dim. The largest [pixel loss](../results/dec09-pixels.csv) is at column 5, row 5. The target projects to (4.47, 4.45) in zero-based coordinates. A [Gaia DR3 neighbor](../catalog/761405666-neighbors.csv) lies 8.94 arcseconds away. A brighter star of G magnitude 13.65 lies 19.33 arcseconds away, compared with 18.22 for the target. The map cannot separate their light. The original [ZTF position checks](../figures/source-checks.png) provide additional evidence about the source.

## Reproduce this snapshot

Run `python analysis/dec09.py` from the study directory in the [study environment](../README.md#reproduce-the-results). The script works offline and regenerates the four result tables and figure. The study integrity check verifies file hashes separately.

The [compressed input](../evidence/targets/761405666/sector111-dec15.npz) preserves TIME, QUALITY and FLUX for all 8,228 rows and the projected target position from the [MAST TESSCut 9 by 9 cutout](https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=103.26111342&dec=10.63303981&x=9&y=9&units=px&sector=111), sector 111, camera 1, CCD 3, retrieved December 25, 2026 UTC. The live service may return a longer time series. Pixel table rows increase upward in the image. Positive values indicate less flux during the core.

The [neighbor table](../catalog/761405666-neighbors.csv) uses [Gaia DR3 via VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I%2F355%2Fgaiadr3&-c=103.26111342+%2B10.63303981&-c.rs=45&-out=Source%2CRA_ICRS%2CDE_ICRS%2CGmag&-out.add=_r&-sort=_r), with catalog positions projected through the cutout WCS without proper-motion propagation. The column `_r` is separation in arcseconds. See [survey credits](sources.md).
