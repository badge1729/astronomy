# Testing nine proposed orbital periods with TESS

[Study 001](../README.md) · [Original period comparisons](period-atlas.md) · [Results by sector](../results/nine-sector-results.csv) · [Data and code ZIP](../evidence/nine-recheck.zip)

**All 15 additional TESS light curves from eight stars agreed more closely with the proposed periods than with Gaia’s published periods.** The ninth star, TIC 235443083, had no additional sector available. Its two rechecked light curves use observations already in the study.

The clearest example is **TIC 46950309**. Two searches of separate TESS observations, each run without the proposed period as input, returned **3.01616 and 3.01728 days**. Both are within 0.04% of the ZTF estimate of 3.016368 days. Gaia lists 8.181608 days.

## Evidence by star

Periods are in days. The last column describes the separate search for a period in each longer observation. Five short observations cover only about 5.5 days and contribute to the prediction test alone.

| TIC | Gaia DR4 | Proposed | TESS sectors checked | What the longer observations showed |
|---|---:|---:|---|---|
| 46950309 | 8.181608 | 3.016368 | 71, 72 | Both searches recovered the proposed period. |
| 284464467 | 5.905316 | 6.060814 | 87, 111 | Sector 87 gave 6.06101 days. |
| 235352094 | 0.823894 | 3.218733 | 87, 111 | Sector 87 gave 3.21955 days. Half the period also predicts much of the signal. |
| 761413361 | 0.231818 | 5.306520 | 87, 111 | Sector 87 gave 5.30449 days. A neighbor lies 2.32 arcseconds away. |
| 235173500 | 1.541021 | 6.526879 | 87, 111 | Sector 87 favored roughly half the period. The eclipses alternate in timing. |
| 372655131 | 10.815254 | 7.826994 | 71, 72 | Both searches favored half the period. The eclipses alternate in width. |
| 64728462 | 4.192287 | 3.797240 | 111 | Only a short additional observation was available. A neighbor lies 3.07 arcseconds away. |
| 235443083 | 0.830963 | 3.198098 | 87, 111 (reused) | Sector 87 gave 3.19881 days using existing data. |
| 84322032 | 2.452789 | 3.436561 | 45, 71 | Both searches recovered the period. The prediction was weak in sector 71 and half the period also fit fairly well. |

## Why half an orbit can look convincing

Seven of ten additional light curves spanning more than 23 days returned the proposed period within 0.1%. Three returned roughly half. If two stars pass in front of each other once each per orbit, a search can pick up the time between eclipses.

![Alternating eclipses differ in timing for TIC 235173500 and in width for TIC 372655131](../figures/alternating-eclipses.png)

The curves align consecutive dips as if they occurred exactly half an orbit apart. On the left the next dip arrives about three hours late. On the right one dip lasts longer. These repeating differences favor the longer orbit in both systems.

## How the comparison works

1. Check the nine catalog periods against the reciprocal of the frequency in ESA’s Gaia DR4 eclipsing binary table. Retrieve additional 5 × 5 pixel cutouts from [MAST TESSCut](https://mast.stsci.edu/tesscut/docs/getting_started.html), using up to two of the latest available standard sectors per target outside the original analysis.
2. For each trial period, align and average measurements from the two original TESS sectors to build a repeating brightness pattern. Predict the measurements in each test sector without shifting the pattern to line up with the new dips.
3. Compare predictions with observations using Pearson correlation. A larger value means closer agreement in shape and timing. Across the 15 additional curves, the median was **0.472** for the proposed periods and **0.006** for the published periods. Even when choosing the best Gaia alternative separately on each test curve, the median was **0.173**. The 303 alternatives cover half, once and twice the published value, each varied by up to 0.1%.
4. Run a separate period search on each test curve. The short observations restrict the search range, so only the longer observations count toward the recovery totals.

The 15 curves include repeated observations of the same stars. The sample was selected for discrepancies. These comparisons cannot measure the overall Gaia error rate, establish discovery priority or exclude every unresolved nearby source. The proposed periods remain provisional.

## Reproduce the tests

Extract the [recheck archive](../evidence/nine-recheck.zip) into a separate directory. Set the environment variable `STUDY` to the absolute path of this study, including its original evidence archives. Use the [study environment](../README.md#reproduce-the-results) and run the commands from the extracted directory.

- Run `python indtest.py` to repeat the period searches and Gaia grid comparison using the included reduced observations and saved baseline scores.
- Run `python comparison.py` to redraw the figure.
- To regenerate the baseline scores from public data, follow the network retrieval steps in the archive’s README.txt first. Verify all 15 additional curves downloaded before regenerating results.

The [sector table](../results/nine-sector-results.csv) marks reused observations with `new_data=False`. The study integrity check covers the saved files. The follow-up analysis runs separately.
