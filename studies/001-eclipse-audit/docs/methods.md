# Regional period audit

[Research overview](../README.md) · [Nine paired solutions](period-atlas.md) · [Complete draw](../catalog/audit.csv)

## Sampling and masking

The [13 study fields](field-study.md) contain 6,527 Gaia DR4 eclipsing-binary candidates with G between 14 and 19.5. Seven objects overlap the 22 additions to the field catalog. Removing those leaves 6,520 eligible IDs. Sort by the hexadecimal SHA-256 digest of the ASCII string `region-20261220|` followed by the decimal source ID, then retain the first 1,000. This gives a deterministic sample without replacement.

The draw is regional. Every draw stays in the denominator, including failures. The ZTF and TESS searches use positions and photometry. Gaia periods enter only after selection of the independent frequency peaks. The design was exploratory and did not have an external preregistration.

## From pixels and measurements to frequencies

1. **ZTF.** Keep unflagged observations within 0.72 arcseconds with acceptable image shape, fit quality and magnitude error. Deduplicate exposure IDs. Center each light curve by its own median and downweight heavily sampled dates. Hold out about a quarter of distinct observing dates, using a fixed seed per sample index. Cleaning and centering precede the split, so the independence applies to period fitting.
2. **TESS.** Select a sector by coverage with preference for the earliest available sector between 27 and 55. Start with quality-zero cadences in a 5 × 5 pixel cutout. Subtract sky, remove slow per-pixel trends and form a spatially weighted light curve. Use outer pixels to estimate common residuals. Retain a simpler reduction for comparison. The cuts at gaps and sector edges and the 27-hour median filter can suppress broad events.
3. **Search.** The [period routines](../analysis/periods/blind.py) use Lomb–Scargle peaks and add box least squares for weaker sinusoidal signals. They refine trial frequencies and integer multiples using a smoothed, phase-binned template. ZTF trials cover approximately 0.1 to 60 days. TESS is limited to 18 days or the sector baseline divided by 1.85, whichever is shorter. The accepted photometric repetition can be shorter than the orbital period.
4. **Prediction.** A usable ZTF fold requires at least 150 points, at least 30 held out, weighted held-out correlation of at least 0.35 and a reduction of at least 10% in held-out squared error against the constant training baseline. The [comparison code](../analysis/periods/adjudicate.py) also tests nearby Gaia frequencies within 0.1% and their half and double alternatives.
5. **Cross-survey screen.** For a TESS baseline of L days the frequency tolerance in cycles per day is the larger of 0.1/L and 0.001 times the reference frequency. Half and double signals are allowed in this cross-survey comparison. The first TESS sector must support the ZTF repetition, disagree with Gaia and correlate with the fixed ZTF profile at least 0.15 in the cleaned series and above 0.10 in the simpler series. The ZTF predictive score must exceed the best nearby Gaia alternative by more than 0.15. Matches to the catalog within 0.1% or at integer ratios of 2 through 8 in either direction are counted separately.

## Counts and validation

| ZTF result | Systems |
|---|---:|
| Near the catalog period | 277 |
| Half or twice the period | 508 |
| Other tested integer ratio | 15 |
| Distinct period | 64 |
| Insufficient measurements or predictive score | 136 |
| Total | 1,000 |

Of the 64 distinct signals, 34 passed the full cross-survey screen. This gives a 3.4% flag yield, with a 95% Wilson interval of 2.4–4.7%. Of the 33 with a usable second TESS sector, 28 passed the repetition test. The second sector checks the predicted shape and independently selected frequency. All accepted measurement counts are for the study sample.

The [two-eclipse fit](../analysis/periods/paired.py) refines two distinct minima in ZTF. Its robust template has a free reference epoch, a common period, a B offset, two widths and depths, and a baseline. A candidate must have at least three ZTF cycles per eclipse, median core dimming above 0.04 mag in both, both dips in both TESS sectors, and both TESS correlations above 0.25. The highest correlation pixel must be within 1.5 pixels of the source. Gaia visits must have model correlation above 0.60, two or more matched dim visits and at most one large unexpected dip. Nine of eleven fitted pairs pass. These criteria are selection rules. They do not assign a probability that a binary interpretation is correct.

## What the period dependence means

![Regional sample and flag yields separated by the published Gaia period](../figures/regional-audit.png)

Ten of 76 stars with catalog periods from 4 to under 35 days were flagged, compared with 23 of 922 below four days. That is a factor of 5.27. Two stars with longer catalog periods are outside these bins. An exploratory two-sided Fisher exact test gives p ≈ 0.000081 before correction for multiple comparisons. Several subgroups were examined. The grouping variable itself is under test, and sensitivity changes with cadence, eclipse shape and the search window. This result motivates an independently selected replication sample.

Gaia visits also contribute to the Gaia catalog. ZTF difference alerts share an instrument with the ZTF fitting series. TESS provides the independent instrument but can blend close stars. Eclipse timing labels were assigned with the proposed period. The screened sample cannot establish population prevalence, a global Gaia error rate, a physical association or discovery priority.

[Subgroup counts and Wilson intervals](../results/group_counts.csv) · [Timing drift sensitivity](../results/timing_check.csv)
