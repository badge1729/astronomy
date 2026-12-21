# Eclipse Audit

[← Astronomy](../../README.md) · Study 001

**Can an orbital period measured from one telescope predict when a star will dim in another?**

This study compares eclipse timing in public Zwicky Transient Facility (ZTF), TESS and Gaia observations. It presents **nine candidate revisions to Gaia DR4 periods** from a regional sample of 1,000 eclipsing-binary candidates, plus a separate [field catalog of 25 systems](docs/field-catalog.md). The data, analysis code and offline checks are included.

[Period atlas](docs/period-atlas.md) · [Field comparison](docs/field-study.md) · [Three target studies](docs/targets.md) · [Methods](docs/methods.md) · [Reproduction guide](docs/reproduce.md)

## One star, two competing periods

For [TIC 235443083](docs/period-atlas.md#tic-235443083), Gaia DR4 lists 0.830963 days. The same observations line up in two narrow eclipses at **3.198098 days**. A fit to 42 TESS eclipse centers across four sectors gives 3.198088 days using the proposed cycle labels. The two refined estimates differ by about 0.9 seconds.

![TIC 235443083. The two minima align at the proposed 3.198098-day period in ZTF, Gaia and four TESS sectors.](figures/tic-235443083.png)

## Results at a glance

| Study | Evidence | Interpretation |
|---|---|---|
| [Period audit](docs/methods.md) | 864 usable ZTF searches, 34 discrepancies supported by TESS, 28 second-sector repeats and 9 two-eclipse candidates | The 3.4% screening yield applies to the 1,000 regional draws. It cannot establish a catalog-wide error rate. |
| [Later observations](docs/period-atlas.md) | 35 negative ZTF alerts after the fitting interval, covering 28 eclipse events on six systems | Every retrieved late detection fell in a predicted window. These are selected detections from the same instrument. |
| [Field search](docs/field-study.md) | 22 additional systems, seven without a prior eclipse classification in the records checked | The matched fields show no evidence for an excess in the target field. |
| [Targeted timing](docs/targets.md) | A 19.005-day joint fit, a 7.286-day signal across four surveys and a 21.253-day orbit at a previously flagged spectroscopic binary | The three systems have different proper motions. The data do not establish a shared origin. |

The 25 field entries comprise the three targeted systems and the 22 additions. The nine proposed revisions belong to the separate audit sample. The hosts are known stellar sources. Identification of an eclipse pattern, a revised period and discovery priority are separate questions. **All proposed classifications and period revisions are provisional.**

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
