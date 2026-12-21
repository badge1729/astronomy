# Do displaced eclipses cluster in the target field?

[Research overview](../README.md) · [Seven candidates](field-catalog.md#seven-candidate-eclipsing-binaries) · [All 25 systems](field-catalog.md#all-25-field-systems) · [Detailed selection results](../catalog/field.csv)

Neither comparison shows an excess of the selected binary signals near the three targeted systems. The tests measure the yield of each observing and selection procedure. They cannot determine the intrinsic fraction of all stars in binaries.

![Rates in the ZTF search and the 13 Gaia fields](../figures/field-comparison.png)

## Two independent ways of defining comparison fields

**ZTF.** Match red and green time series in 16 detector quadrants across fields 514, 513 and 461. Of 199,911 matched pairs, 101,750 are in the target field. Search individual nights for deep dimming, infer candidate periods from integer counts of intervening orbits, then fit two recurring eclipse profiles. The fit penalizes predicted eclipses that fall on observed bright nights. The common selection requires periods of 4 to 35 days, both eclipses detected on multiple cycles and in both bands, depths of at least 0.08 mag, and a phase displacement from 0.5 of 0.05 to 0.35 cycles. See the exact [field cuts](../analysis/field/check.py).

**Gaia.** Use a circle of radius 1.5° centered at RA 103.7°, Dec +9.4° and twelve circles separated in Galactic longitude by steps of 3.5° at Galactic latitude +5.0114°. Restrict the population to G magnitudes 14 through 19.5. The catalog comparison selects similar periods, eclipse depths and phase displacements, with two fitted durations no longer than 0.18 cycles. This uses a different population and a different method from the ZTF search.

| Comparison | Target | Controls combined | Rate ratio | 95% interval |
|---|---:|---:|---:|---:|
| ZTF uniform screen | 6 / 101,750 | 15 / 98,161 | 0.386 | 0.123–1.052 |
| Gaia catalog selection | 3 / 190,751 | 57 / 2,173,552 | 0.600 | 0.120–1.843 |

The intervals condition on the total count and transform the exact binomial interval to a rate ratio. Of 2,304 artificial eclipse injections, 776 were recovered. These recovery tests probe the simulated signals and cadence. They are excluded from the astronomical catalog.

[Gaia field counts](../results/gaia_counts.csv) · [Gaia comparisons](../results/gaia_stats.csv) · [ZTF counts](../results/rates.csv) · [ZTF comparisons](../results/rates_stats.csv)

## How 22 additions enter the catalog

The uniform screen returned 21 signals. Two were targeted systems already in the study. One additional trial at 9.707 days failed period review. Of the other 18, one required a longer orbit outside the screen. The remaining 17 enter the reviewed comparison with the two targeted recoveries, yielding five in the target field and 14 in the controls. The extended catalog also includes the longer orbit, a supplemental alias recovery and three systems with smaller offsets. This gives 22 additions. The three targeted systems are counted once each in the 25-row catalog.

Fifteen of the 22 additions already carried a binary eclipse flag or label. Seven had no such label in the records checked. The latter include other types of recorded variability. Two of the most informative historical checks and one unresolved alias case are highlighted below.

## Archival tests

![Pan-STARRS measurements and simultaneous ZTF photometry of a neighbor](../figures/historical-eclipses.png)

### TIC 438485644

**Gaia DR4 3355808585757710848** · RA 100.31006495° · Dec +13.96875214° · ZTF field 513

Gaia labels this star non-variable. The **20.061413-day** ZTF fit predicts no dip deeper than 0.04 mag at any of Gaia’s 54 visits. ZTF sampled eclipse A on seven cycles and B on six. The TESS fit gives **20.061416 days**. All four retrieved ZTF dimming alerts after the fit interval fall in predicted windows.

Two Pan-STARRS y exposures on 2 April 2012 show drops of 0.231 and 0.297 mag. A fixed timing model predicts 0.244 and 0.309 mag. The calibration used 29 and 25 field stars. The near-equal-brightness source 8.39 arcseconds away stays close to baseline during both eclipse types in ZTF. TESS sectors 111 and 1751 also sample the predicted B minimum.

[See both eclipses and the nearby star](../figures/historical-eclipses.png) · [ZTF and TESS fits](../catalog/field.csv) · [Gaia sampling](../figures/discoveries.png)

### TIC 235444164

**Gaia DR4 3157351993985007616** · RA 104.02817478° · Dec +8.40498038° · ZTF field 514

The proposed **13.149639-day** period accounts for eclipses missed by the 26.299-day trial. The TESS fit gives **13.149596 days**. Three Gaia visits fall where the model predicts dimming above 0.04 mag. All three show dimming above that threshold.

On 24 November 2012 the calibrated Pan-STARRS g drops are 0.100 and 0.077 mag, against predictions of 0.088 and 0.069 mag. The exposures have 41 and 40 controls. A Gaia neighbor 2.52 arcseconds away is 3.09 mag fainter in G. Differences between bandpasses limit the inference from that contrast.

Each Pan-STARRS pair samples one event. Both stars may still have unresolved companions. The historical measurements were compared to fixed schedules. The passbands and eclipse depths can differ between surveys.

[Compare the historical exposures](../figures/historical-eclipses.png) · [Photometry](../results/legacy.csv)

### TIC 235552187

**46.431905 days.** Six observed TESS minima and four intervening flat windows favor twice the initial 23.216-day trial. The longer period lies outside the comparison range. The second dip lacks a corresponding difference alert and a sector 72 difference maximum is off center. Additional Pan-STARRS and TESS coverage did not supply a useful new event. Sparse infrared observations are inconclusive.

![The 23.216-day trial predicts intervening events that TESS did not see](../figures/alias-test.png)

[Historical measurements](../results/legacy.csv) · [Neighbor checks](../results/neighbors.csv) · [Additional TESS events](../results/holdout.csv)
