# Eclipse Audit

[← Astronomy](../../README.md) · Study 001 · [Reproduce the results](#reproduce-the-results) · [Data and code](#research-files)

## Which stars eclipse, and how often?

| Finding | Strongest evidence |
|---|---|
| [**7 possible new eclipse classifications**](docs/field-catalog.md#seven-candidate-eclipsing-binaries) | [TIC 438485644](docs/field-study.md#tic-438485644) repeats every **20.061413 days**. [TIC 235444164](docs/field-study.md#tic-235444164) repeats every **13.149639 days**. For each star, two images from 2012 caught one predicted eclipse. |
| [**9 proposed Gaia DR4 period revisions**](docs/period-atlas.md) | For [TIC 235443083](docs/period-atlas.md#tic-235443083), the two eclipses align at **3.198098 days**. Gaia lists **0.830963 days**. [Compare both periods](figures/tic-235443083.png). |
| [**3 targeted timing studies**](docs/targets.md) | [TIC 761405666](docs/targets.md#tic-761405666) shows a 19-day cycle. [December 9 TESS observations](docs/dec09.md) show a dip at the expected time in a crowded field. [TIC 235338359](docs/targets.md#tic-235338359) has observations from four surveys. [TIC 235491057](docs/targets.md#tic-235491057) adds eclipse timing to an existing spectroscopic binary flag. |

All host stars were known. The seven cases lacked an eclipse classification in the [records checked](docs/sources.md#cross-identification-and-prior-work). The classifications and periods are provisional, and earlier reports under other names remain possible.

![ZTF and Gaia observations folded on the two proposed periods. Both stars show two dips. Gaia missed the deep eclipses of TIC 438485644.](figures/discoveries.png)

*ZTF measurements are circles. Gaia visits are diamonds. The dashed lines mark the fitted eclipse centers. [How to read the figure](docs/data.md#the-discovery-plot)*

## Evidence for the two leading cases

### TIC 438485644

ZTF recorded eclipse A in seven cycles and B in six. The ZTF and TESS timing fits give **20.061413** and **20.061416 days**. The nearest similarly bright star, 8.39 arcseconds away, stays near its usual brightness during both dips. An unresolved companion remains possible.

[2012 observations and neighbor check](docs/field-study.md#tic-438485644) · [Field measurements](catalog/field.csv) · [Additional TESS coverage](results/holdout.csv)

### TIC 235443083

The second eclipse occurs 62.2% of the way through the proposed orbit. Using the ZTF cycle counts, a fit to 42 TESS eclipse centers in four sectors gives **3.198088 days**, about 0.91 seconds from the ZTF estimate. The agreement tests timing across instruments and depends on those cycle counts.

[Side-by-side light curves](docs/period-atlas.md#tic-235443083) · [Individual TESS timings](results/TIC235443083-times.csv) · [Timing fit](results/clock413.csv)

**[Follow-up on all nine periods](docs/period-recheck.md)** · Across eight stars, all 15 additional TESS light curves fit the proposed periods better than the Gaia periods. For TIC 235443083, the recheck used existing observations.

## What the wider search found

- **Period audit.** Of 1,000 regional Gaia candidates, 864 had usable ZTF searches. TESS supported 34 discrepancies. Of 33 with another usable sector, 28 repeated. Nine passed the [two-eclipse checks](docs/methods.md#counts-and-validation).
- **Later detections.** All 35 later ZTF dimming alerts retrieved for six of the nine stars fell in the predicted windows, spanning 28 events. Those alerts sample detections only. [Alert counts by star](docs/period-atlas.md)
- **Period dependence.** Stars listed at 4 to under 35 days were flagged about 5.3 times as often as those below four days. This exploratory result needs an independent sample. [Selection effects](docs/methods.md#what-the-period-dependence-means)
- **Field comparison.** The [25 field systems](docs/field-catalog.md#all-25-field-systems) include the three targeted systems and 22 additions. Both field comparisons found [no evidence of a local excess](docs/field-study.md). The three targets also show [no convincing synchronization](docs/targets.md#could-the-stars-be-related).

## Reproduce the results

Use CPython 3.12. From the astronomy repository root, enter the study directory first. The integrity check needs only the standard library.

```sh
cd studies/001-eclipse-audit
python verify.py --integrity
python -m venv .venv
```

Activate the environment with `source .venv/bin/activate` on Linux or macOS, or `.\.venv\Scripts\Activate.ps1` in PowerShell. Then run the following commands.

```sh
python -m pip install --only-binary=:all: --require-hashes -r requirements.lock
python verify.py --full
python render.py build/plots
```

After installation the checks and figure generation work offline. The full check recalculates comparison scores for all 1,000 stars and repeats 27 frequency searches for the nine shortlisted systems. The [guide](docs/reproduce.md) distinguishes raw survey inputs, processed photometry, cached peaks and fresh fits.

## Research files

| File | Contents |
|---|---|
| [Field sample](catalog/field-25.csv) · [Detailed field fits](catalog/field.csv) | Identifiers, coordinates, periods and survey diagnostics |
| [All 1,000 draws](catalog/audit.csv) · [34 flagged systems](catalog/review.csv) · [9 candidate revisions](catalog/revisions.csv) | The complete selection trail, including unresolved searches |
| [Evidence](evidence/) · [Data dictionary](docs/data.md) | Reduced measurements, timing tables, matched controls and simulated trials |
| [Analysis](analysis/) · [Tests](tests/) | Search routines, scoring, refitting and failure cases |
| [Source requests](provenance/requests.csv) · [Credits](docs/sources.md) | Public archive queries and references |

Research snapshot · 20 December 2026 · [MIT License](LICENSE) · [Data credits and attribution](NOTICE.md)
