# Nine candidate orbital period revisions

**[TIC 235443083](#tic-235443083) shows why the period matters.** Two dips line up at **3.198098 days** and scatter at the Gaia DR4 value of **0.830963 days**. [Compare both folds](../figures/tic-235443083.png) or inspect the [42 accepted TESS timings](../results/TIC235443083-times.csv).

[Follow-up tests for all nine stars](period-recheck.md) · See which periods a fresh search recovered and why three searches favored half an orbit.

These nine systems passed the two-eclipse checks in a regional sample of 1,000 Gaia candidates. Their proposed periods need independent review. Each comparison uses the same measurements twice. The left column uses Gaia DR4’s catalog period. The right uses a two-eclipse fit to ZTF. A narrow dip recurring at the same phase across surveys supports the proposed period. A dispersed cloud can also arise from imperfect detrending, blending or a changing light curve.

[Research overview](../README.md) · [Criteria and limitations](methods.md) · [Machine-readable fits](../catalog/revisions.csv) · [All 34 flags](../catalog/review.csv)

| TIC | Gaia days | ZTF days | Phase B | ZTF cycles A / B | Later alerts |
|---|---:|---:|---:|---:|---:|
| [235443083](#tic-235443083) | 0.830963 | 3.198098 | 0.6220 | 5 / 3 | 0 |
| [46950309](#tic-46950309) | 8.181608 | 3.016368 | 0.5011 | 5 / 7 | — |
| [235352094](#tic-235352094) | 0.823894 | 3.218733 | 0.4989 | 22 / 20 | 6 |
| [84322032](#tic-84322032) | 2.452789 | 3.436561 | 0.5003 | 18 / 22 | 8 |
| [64728462](#tic-64728462) | 4.192287 | 3.797240 | 0.4360 | 11 / 17 | 0 |
| [761413361](#tic-761413361) | 0.231818 | 5.306520 | 0.4503 | 8 / 10 | 7 |
| [284464467](#tic-284464467) | 5.905316 | 6.060814 | 0.4486 | 14 / 7 | 4 |
| [235173500](#tic-235173500) | 1.541021 | 6.526879 | 0.5202 | 13 / 10 | 4 |
| [372655131](#tic-372655131) | 10.815254 | 7.826994 | 0.4974 | 15 / 7 | 6 |

The cycle counts refer to different sampled eclipse cores. A dash marks unavailable alert coverage. Zero means a retrieved series with no negative alerts beyond the fit. Reductions and formal errors follow the [data guide](data.md).

Across the eight systems with a usable series, 180 negative alerts fell in the model windows. Thirty-five of them covered 28 distinct eclipse events on six stars after the fitted series ended. This measures timing agreement conditional on a negative detection. It does not measure the fraction of predicted eclipses that were actually observed.

## TIC 235443083

Gaia DR4 3157477402730502656 · ICRS 104.01690526°, +8.86720248° · G 16.49

**3.19809843 ± 0.00000489 days** from ZTF. The fitted depths are 0.519 and 0.472 mag. The validation uses TESS sectors 33 and 6. Gaia recorded dimming of at least 0.04 mag at 2 of 2 visits where the model predicts that depth.

The second dip occurs far from half a cycle. A separate timing regression on 42 TESS eclipse centers from sectors 6, 33, 87 and 111 gives 3.198087859 ± 0.000001697 days. Its cycle labels follow the ZTF solution. The two fitted periods differ by about 0.91 seconds. A change in separation between eclipses reaches only 1.7 formal standard errors.

![TIC 235443083 folded at 0.830963 and 3.198098 days](../figures/tic-235443083.png)

[Return to the table](#nine-candidate-orbital-period-revisions)

## TIC 46950309

Gaia DR4 3372133649071092608 · ICRS 97.39209694°, +18.96420654° · G 15.37

**3.01636750 ± 0.00002458 days** from ZTF. The fitted depths are 0.372 and 0.132 mag. The validation uses TESS sectors 43 and 44. Gaia recorded dimming of at least 0.04 mag at 4 of 4 visits where the model predicts that depth.

The two eclipses have quite different depths. A TESS input list also contains the source. ATLAS lists a dubious signal at 5.887811 days. No usable negative-alert history was recovered.

![TIC 46950309 folded at 8.181608 and 3.016368 days](../figures/tic-46950309.png)

[Return to the table](#nine-candidate-orbital-period-revisions)

## TIC 235352094

Gaia DR4 3157322238451158016 · ICRS 103.51628275°, +8.21325997° · G 15.72

**3.21873308 ± 0.00000399 days** from ZTF. The fitted depths are 0.273 and 0.072 mag. The validation uses TESS sectors 33 and 6. Gaia recorded dimming of at least 0.04 mag at 2 of 2 visits where the model predicts that depth.

The two minima are nearly half a cycle apart. The shallow secondary eclipse matters for distinguishing a full orbit from the shorter repetition. All 37 difference alerts sample the deeper minimum.

![TIC 235352094 folded at 0.823894 and 3.218733 days](../figures/tic-235352094.png)

[Return to the table](#nine-candidate-orbital-period-revisions)

## TIC 84322032

Gaia DR4 3383735768784954240 · ICRS 96.13088922°, +24.90968864° · G 16.85

**3.43656136 ± 0.00000564 days** from ZTF. The fitted depths are 0.366 and 0.089 mag. The validation uses TESS sectors 43 and 44. Gaia recorded dimming of at least 0.04 mag at 3 of 3 visits where the model predicts that depth.

The shallower eclipse is about 0.09 mag deep. Eight alerts follow the last ground-based light-curve point. Both TESS sectors show the two dips, with weaker template correlations than for TIC 235443083.

![TIC 84322032 folded at 2.452789 and 3.436561 days](../figures/tic-84322032.png)

[Return to the table](#nine-candidate-orbital-period-revisions)

## TIC 64728462

Gaia DR4 3055641499059697280 · ICRS 111.95423893°, -5.42360180° · G 15.90

**3.79723969 ± 0.00000648 days** from ZTF. The fitted depths are 0.507 and 0.254 mag. The validation uses TESS sectors 34 and 7. Gaia recorded dimming of at least 0.04 mag at 3 of 3 visits where the model predicts that depth.

The phase separation departs from half a cycle. A neighbor lies about 3.07 arcseconds away. The alert data cover both dips but do not extend the fitted ZTF baseline.

![TIC 64728462 folded at 4.192287 and 3.797240 days](../figures/tic-64728462.png)

[Return to the table](#nine-candidate-orbital-period-revisions)

## TIC 761413361

Gaia DR4 3159074550747369856 · ICRS 103.18087794°, +10.74944973° · G 15.67

**5.30651986 ± 0.00002567 days** from ZTF. The fitted depths are 0.210 and 0.183 mag. The validation uses TESS sectors 33 and 6. Gaia recorded dimming of at least 0.04 mag at 9 of 9 visits where the model predicts that depth.

Source attribution needs particular care. A neighbor lies 2.32 arcseconds away. TIC 235294650 points to the same position as TIC 761413361, and VSX lists 3.78844 days for the source. This solution should be compared to both catalog periods.

![TIC 761413361 folded at 0.231818 and 5.306520 days](../figures/tic-761413361.png)

[Return to the table](#nine-candidate-orbital-period-revisions)

## TIC 284464467

Gaia DR4 3111330349957953024 · ICRS 108.90371620°, +0.58824458° · G 16.85

**6.06081386 ± 0.00000722 days** from ZTF. The fitted depths are 0.579 and 0.590 mag. The validation uses TESS sectors 33 and 7. Gaia recorded dimming of at least 0.04 mag at 5 of 5 visits where the model predicts that depth.

The proposed period differs from the Gaia value by about 2.6%. Similar eclipse depths make the spacing of the two minima especially informative. Four later detections agree with the proposed schedule.

![TIC 284464467 folded at 5.905316 and 6.060814 days](../figures/tic-284464467.png)

[Return to the table](#nine-candidate-orbital-period-revisions)

## TIC 235173500

Gaia DR4 3351264750875446912 · ICRS 102.40733276°, +11.12631919° · G 17.43

**6.52687864 ± 0.00000738 days** from ZTF. The fitted depths are 0.618 and 0.570 mag. The validation uses TESS sectors 33 and 6. Gaia recorded dimming of at least 0.04 mag at 3 of 3 visits where the model predicts that depth.

Both minima are deep. Sixteen difference alerts fall in the eclipse windows, with four of those detections outside the fitted time span.

![TIC 235173500 folded at 1.541021 and 6.526879 days](../figures/tic-235173500.png)

[Return to the table](#nine-candidate-orbital-period-revisions)

## TIC 372655131

Gaia DR4 3357661572087553664 · ICRS 101.73911442°, +15.81438297° · G 16.64

**7.82699436 ± 0.00001532 days** from ZTF. The fitted depths are 0.499 and 0.318 mag. The validation uses TESS sectors 33 and 6. Gaia recorded dimming of at least 0.04 mag at 3 of 3 visits where the model predicts that depth.

Twenty negative ZTF alerts fall at A and eight at B. Six come after the fitted light curve. The paired minima are separated by almost half an orbit and have different depths.

![TIC 372655131 folded at 10.815254 and 7.826994 days](../figures/tic-372655131.png)

[Return to the table](#nine-candidate-orbital-period-revisions)
