# Astronomy

Reproducible studies of public astronomical observations. Each study includes the measurements behind its claims, the analysis code, and instructions for checking the results.

## 001 · [Eclipse Audit](studies/001-eclipse-audit/)

**Which orbital period predicts when a star will dim?** ZTF and TESS light curves support nine candidate revisions to Gaia DR4 periods in a regional sample of 1,000 eclipsing-binary candidates. A separate study of 25 systems tests whether the target field contains an unusual concentration of binaries.

For TIC 235443083, the proposed 3.198098-day orbit aligns two eclipses across four TESS sectors. The panels below compare it with the 0.830963-day catalog period using the same observations.

![Eclipse timing for TIC 235443083 at two competing periods](studies/001-eclipse-audit/figures/tic-235443083.png)

[Nine period comparisons](studies/001-eclipse-audit/docs/period-atlas.md) · [Field catalog](studies/001-eclipse-audit/docs/field-catalog.md) · [Methods and limits](studies/001-eclipse-audit/docs/methods.md) · [Reproduce the analysis](studies/001-eclipse-audit/docs/reproduce.md)

The proposed classifications and period changes are provisional. The study distinguishes signals measured independently across surveys from checks that reuse the same data.

### Check the research files

With Python 3.12, run the integrity check from the repository root. It requires no third-party packages.

```sh
cd studies/001-eclipse-audit
python verify.py --integrity
```

## License and attribution

The original code and documentation use the [MIT License](LICENSE). Survey data and third-party material retain their respective terms. See the [archive credits and references](studies/001-eclipse-audit/docs/sources.md).
