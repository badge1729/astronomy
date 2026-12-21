# Data dictionary

[Overview](../README.md) · [Provenance](sources.md) · [Reproduction](reproduce.md)

## The discovery plot

The [two-star overview](../figures/discoveries.png) shows every reduced ZTF point and Gaia visit for [TIC 438485644](field-study.md#tic-438485644) and [TIC 235443083](period-atlas.md#tic-235443083). Each panel covers one proposed orbit, starting 0.18 cycles before eclipse A. Divide elapsed time from the fitted A epoch by the ZTF period and wrap the result into that interval. The dashed lines mark the two fitted centers. A larger magnitude residual means a fainter star and appears lower on the plot.

The left panel uses 1,415 ZTF points and 54 Gaia visits from the field archive. The right panel uses 221 ZTF points and 50 Gaia visits from the period audit. No observations are averaged into phase bins here. Distinct filters can give different eclipse depths. The [period comparison](../figures/tic-235443083.png) adds TESS and shows the alternative Gaia period.

## Conventions

Positions are ICRS degrees at Gaia DR4 epoch 2017.5 unless a survey table labels a different epoch. Parallaxes are in milliarcseconds and proper motions are in milliarcseconds per year. Keep Gaia source, alert and ZTF object identifiers as text or exact integers. Never convert them to floating point. Public Gaia ID columns include a catalog prefix to prevent rounding in spreadsheet applications.

Periods, offsets, epochs and durations are in days except columns specifying hours or minutes. A is the reference eclipse. B occurs at phase `(offset / period) mod 1`. The positive phase is the time from A to the following B as a fraction of an orbit. A signed offset can put the nearest B before A. The earlier and deeper eclipse labels are model conventions. Magnitudes increase when the target dims.

ZTF model epochs are HJD UTC. Internal time series mostly use HJD minus 2,400,000.5. TESS timing uses the approximate conversion BJD TDB minus 0.0008 days before applying the same zero point. Gaia CCD times are converted from TCB to UTC. Heliocentric and barycentric reference positions differ by several seconds. This approximation is sufficient for the broad eclipse windows. Formal errors are conditional on the chosen alias and model. Blank cells indicate missing measurements or tests that were not applicable.

## Public tables

| Path | Interpretation |
|---|---|
| [field-25.csv](../catalog/field-25.csv) | Distinct field objects with sky positions, astrometric uncertainties, period and selection group. Parallaxes are catalog values. The tentative bias is recorded separately. |
| [field.csv](../catalog/field.csv) | 22 additions. Widths are full model durations in hours. The edge-on eccentricity floor is a point-conjunction proxy. TESS periods use ZTF-guided cycle assignments. The `Original` region means ZTF field 514. |
| [timing-pair.csv](../catalog/timing-pair.csv) | ZTF ephemerides, depth, phase and TESS timing solutions for the 7.29 and 21.25 day systems. The 19-day fit is in [fits.csv](../evidence/targets/761405666/fits.csv), row `joint`. |
| [audit.csv](../catalog/audit.csv) | Every draw. `seq` links reduced data to tables. `circle` is the Galactic longitude step relative to the central field. `ztf_fold` and `tess_fold` are independent photometric repetitions in days. `zt_good`, `both` and `lead` represent nested selection steps. |
| [review.csv](../catalog/review.csv) | 34 discrepancies. `replicated` records the second TESS test. `two_dips` selects a fit attempt. `checked` is the final paired selection. A missing checked value indicates no paired fit. Preliminary priorities do not define the final set. |
| [revisions.csv](../catalog/revisions.csv) | Nine shortlisted systems. `P_Gaia` is the catalog period. `P_ZTF` is the refined paired period. `epoch` is full HJD. Depths are in magnitudes. `late` counts retrieved negative detections more than 0.1 day past the last ZTF fit point. |
| [group_counts.csv](../results/group_counts.csv) | Counts by catalog period, fit family, quality, visits, brightness and field. Rows from different grouping variables overlap. |
| [clock413.csv](../results/clock413.csv) | TIC 235443083 timing solution. A negative B offset is converted to positive phase modulo one. The [individual times](../results/TIC235443083-times.csv) include the fitted times and acceptance flag. |

The held-out ZTF score `z_r2` is one minus the ratio of prediction error to the constant training baseline error, both weighted squared errors. Negative values indicate poorer prediction than the baseline. `delta_r2` subtracts the best of the three nearby catalog alternatives. `jackknife_d` measures sensitivity to deleting seasons within a local search window. It cannot measure alias uncertainty. The paired model uses half-widths `wa` and `wb` in days.

## Reduced inputs

Files in [evidence](../evidence/) are study-specific reductions. The verifier reads numerical arrays without pickle. Numbered files use the decimal `seq` from the period audit or a ZTF red-band object ID in the field analysis.

| Bundle | Key files |
|---|---|
| `field.zip` | Matched object pairs, field denominators, Gaia shape cuts, accepted and rejected trials, simulation outcomes, reduced ZTF, Gaia and TESS series, box-search peaks, timing windows and alert memberships. `z<ID>.npy` stores time, magnitude residual, uncertainty and band code. |
| `audit.zip` | Sampling frame, excluded IDs, reference table, independent peaks in `blindz` and `blindt`, second-sector estimates, review tables, timing fits, Gaia visits, neighbor controls and negative alerts. |
| `ztf.zip` | `phot/z<N>.npy` columns are reduced time, clipped magnitude residual, effective error, band code (1 g, 2 r, 3 i), held-out indicator, and unclipped residual. |
| `tess-a.zip` and `tess-b.zip` | `phot/t<N>.npy` for indices 1–500 and 501–1,000. Columns are reduced time, positive dimming after background regression and positive dimming before regression. |
| `tess-repeat.zip` | `phot/b<N>.npy` uses the same convention for a different TESS sector. |
| [targets](../evidence/targets/) | Selected observations and diagnostics. The filename stem `north` identifies TIC 235338359, `south` identifies TIC 235491057. Spectral CCF velocity axes use km/s. |
| [association](../evidence/association/) | Source order is TIC 761405666, 235338359, 235491057. Simulated triples and phase tests are controls. The 3 kpc scale illustrates projected speeds and distances under an assumed common distance. |

Some attempted series have insufficient coverage to support a fit and have no stored array. TESS flux series from the targeted study can have the opposite sign convention to the period audit. The model code applies the appropriate sign before fitting.
