# Validation boundaries

The offline checks are intended for review of a trusted copy. Run the study [verifier](../verify.py). It checks every file named by the release inventory before executing the numerical analyses. The verification entry point pins the inventory digest. The verifier itself and the inventory are outside the file list to avoid circular hashes. A trusted commit or independently obtained ZIP checksum is the starting point for authenticity.

Reduced input ZIPs are expanded into temporary directories. The verifier limits expanded size, rejects duplicate names and unsafe paths, and accepts only CSV, JSON and numerical NumPy files. The raw data reducers are separate local analysis tools. Do not use them on untrusted downloaded files. The acquisition URLs are passive records. The default workflow makes no calls to telescope services.

The [test suite](../tests/test_release.py) checks a modified period, missing and incomplete inventories, missing measurements, invalid members, extraction limits, optimization behavior and sample membership. The [CI workflow](../../../.github/workflows/001-eclipse-audit.yml) installs hash-pinned wheels, runs the negative cases in both interpreter modes, recalculates the full scores and renders the comparison plots. It requires no survey credentials.

## What could change a conclusion?

- A spatially resolved observation could assign a dip to a neighboring source. A subpixel correlation peak in TESS cannot exclude that possibility.
- A period alias can remain convincing over sparse observations. Predictions beyond the fit baseline, different cadences and both eclipse types are the most useful tests.
- Published errors on fitted periods are conditional on the choice of model. Alternative cycles can shift a period far beyond its formal error.
- Rates reflect the selected fields and their sensitivity. Validate any proposed population dependence in an independent, preselected sample.
- Cross-matching can miss earlier identifications. Treat a previously unrecognized eclipse pattern and a previously unknown star as distinct claims.

## Updating a snapshot

Record changes to the data source, thresholds, fitting model and resulting catalog together. Review the diff before computing new checksums. On an intentionally revised snapshot run `python tools/inventory.py` from the study directory after staging the files to include. The inventory is scoped to this study, so changes in other studies leave it intact. Review the changes to `inventory.json` and `verify.py` and rerun the full tests. Do not refresh hashes to resolve an unexplained integrity failure.
