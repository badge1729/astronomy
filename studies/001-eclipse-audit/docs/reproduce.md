# Reproduce the analysis

[Study overview](../README.md) · [Table definitions](data.md) · [Methods](methods.md)

## Environment

Use CPython 3.12. From the repository root run `cd studies/001-eclipse-audit`. Run all commands below from that directory. Start with a trusted source snapshot. The inventory detects accidental alterations relative to this snapshot. Someone able to replace the verifier can also change the expected digest.

```sh
python verify.py --integrity
python -m venv .venv
```

On Linux and macOS run `source .venv/bin/activate`. On Windows PowerShell run `.\.venv\Scripts\Activate.ps1`. Install the numerical environment from the hashed wheel list.

```sh
python -m pip install --require-hashes --only-binary=:all: -r requirements.lock
python -m pip check
python -m unittest discover -s tests -v
python -O -m unittest discover -s tests -v
python verify.py --full
python render.py build/plots
```

Package installation requires a compatible wheel index or local wheel cache. The analyses and tests require no internet, API key or credentials. Verification expands reduced files under a private temporary directory and removes the directory on completion. Reserve at least 500 MB of temporary space in addition to the checkout and Python environment. The renderer requires a new destination directory. It writes the [two-star discovery plot](data.md#the-discovery-plot), nine comparative folds and one historical panel.

## What to expect

| Command | Scope |
|---|---|
| `python verify.py --integrity` | Validate the inventory digest and every enumerated file. Only the Python standard library is needed. |
| `python verify.py` | Refit the three targets, repeat association simulations, check the field selection, recover the regional sample, test archival measurements, apply the second-sector test and refit the paired systems and the four-sector clock. Uses saved discovery scores. |
| `python verify.py --full` | Also recalculate the comparison scores for all 1,000 draws using saved candidate frequencies, and repeat the blind searches for the nine shortlisted systems in ZTF and both TESS sectors. |
| `python verify.py --all-peaks` | Also recompute each stored frequency with a valid peak from the reduced time series. This is the most expensive mode. |
| `python verify.py --study periods --full` | Limit numerical work to the audit. The other study choices are `targets` and `field`. All modes verify the inventory first. |

A successful numerical run ends with `PASS` and exit code zero. A missing, truncated or changed inventoried file should stop the run. Tests include an edited 99-day result and an optimized-Python invocation. It is possible for numerical libraries to produce slightly different local minima on another architecture. Investigate differences before modifying tolerances or releasing revised results.

Expected counts are 25 distinct field systems, including 22 additions, 864 usable ZTF searches among 1,000 draws, 34 review flags, 28 repeats, 9 paired systems and 42 accepted centers for TIC 235443083. The posterior interpretation of a catalog period and the priority of a particular classification require separate scientific work.

## Reuse the analysis

[blind.py](../analysis/periods/blind.py) provides the frequency search with no catalog period input. This example searches the audit ZTF training series for TIC 235443083.

```python
import io
import sys
import zipfile
import numpy as np

sys.path.insert(0, "analysis/periods")
from blind import getpeaks, optimize

with zipfile.ZipFile("evidence/ztf.zip") as archive:
    series = np.load(io.BytesIO(archive.read("phot/z413.npy")), allow_pickle=False)
t, y, error = series[series[:, 4] == 0, :3].T
candidates, _, _ = getpeaks(t, y, error)
frequency, score = optimize(t, y, error, candidates)
print(round(1 / frequency, 6))  # 3.198057 days
```

The training-only estimate precedes the refined two-eclipse fit. The [paired model](../analysis/periods/paired.py) uses the full ZTF series to refine both minima. The TESS timing fit uses individually fitted eclipse centers.

## Scope of raw reconstruction

The repository starts verification from reduced survey time series and archived selection tables. It omits the original multi-gigabyte ZTF Parquet files, full survey responses and raw telescope cutouts. The [request list](../provenance/requests.csv) records the public archive endpoints. Remote responses can change. The source filenames in the list describe the original retrievals, including ancillary catalog checks. They are provenance labels, never instructions to write to those paths.

For the field search, filter to study `field` and the 32 Parquet filenames. In a fresh working directory, place the field 514 files one level above the working directory and the field 513 and 461 files inside. Run [prepare.py](../analysis/field/prepare.py), [seek.py](../analysis/field/seek.py), [refine.py](../analysis/field/refine.py) and [inject.py](../analysis/field/inject.py) in order using absolute script paths. These research scripts reuse existing intermediate files, so use a separate workspace for every new run. The supplemental searches are excluded from the uniform rate test.

For the period audit, [reduce.py](../analysis/periods/reduce.py) contains `zload(filename, i, ra, dec)` for local ZTF tables and `tload(filename)` for a single local MAST 5 × 5 pixel FITS cutout ZIP. The latter returns the series, pixel location, sector and image scatter. Use the positions and indices from the audit. No automated remote downloader is part of the verification path. Follow each archive's request limits.

The archive-based checks do not repeat an exhaustive catalog or literature search. They cannot exclude every unresolved blend, verify raw detector calibration, or establish a unique physical orbit.
