# Astronomy

Each study pairs findings from public astronomical observations with the data and code needed to check them.

## Study 001 · [Eclipse Audit](studies/001-eclipse-audit/)

**Gaia lists [TIC 438485644](studies/001-eclipse-audit/docs/field-study.md#tic-438485644) as non-variable. Two other telescopes see it dim twice every 20 days.** For [TIC 235443083](studies/001-eclipse-audit/docs/period-atlas.md#tic-235443083), a **3.198-day** orbit fits both eclipses better than the **0.831-day** period in Gaia DR4.

[**7 candidate eclipsing binaries**](studies/001-eclipse-audit/docs/field-catalog.md#seven-candidate-eclipsing-binaries) · [**9 proposed period revisions**](studies/001-eclipse-audit/docs/period-atlas.md) · [**3 timing studies**](studies/001-eclipse-audit/docs/targets.md)

![TIC 438485644 and TIC 235443083 each show two dips in ZTF measurements. The Gaia visits miss the deep dips on the left and sample dimming on the right.](studies/001-eclipse-audit/figures/discoveries.png)

*Each dot or diamond is an observation. Stacking repeated orbits reveals two dips, A and B. Lower points mean less light.* [Read the plot](studies/001-eclipse-audit/docs/data.md#the-discovery-plot)

### What the observations show

**[TIC 438485644 · An eclipse pair Gaia missed](studies/001-eclipse-audit/docs/field-study.md#tic-438485644)**

The Zwicky Transient Facility (ZTF) and NASA’s TESS satellite both recover a **20.0614-day** cycle. None of Gaia’s 54 visits fell where the model predicts more than 0.04 magnitudes of dimming. Two Pan-STARRS images from 2012 caught the star fading on schedule. [See the historical measurements and nearby star](studies/001-eclipse-audit/figures/historical-eclipses.png)

**[TIC 235443083 · A different orbital period](studies/001-eclipse-audit/docs/period-atlas.md#tic-235443083)**

Using the proposed cycle counts, a fit to [**42 eclipse times**](studies/001-eclipse-audit/results/TIC235443083-times.csv) from four TESS sectors gives a period just **0.91 seconds** shorter than the ZTF estimate. [Compare the same observations at both periods](studies/001-eclipse-audit/figures/tic-235443083.png)

**[TIC 761405666 · A repeating pattern behind an alert](studies/001-eclipse-audit/docs/targets.md#tic-761405666)**

The source of alert ZTF20aaixazm shows two unequal eclipses every **19.005155 days** in combined ZTF and TESS measurements. Their spacing suggests an eccentric orbit. [Inspect the joint timing fit](studies/001-eclipse-audit/figures/joint-fit.png)

### Scope and limitations

The stars were already cataloged. The proposed findings concern **which stars eclipse and how often**. Seven of the 22 additions to the field survey had no eclipse classification in the records searched. A separate audit of 1,000 Gaia candidates yielded nine proposed period revisions. Both sets are provisional. [Catalog coverage and limits](studies/001-eclipse-audit/docs/sources.md#cross-identification-and-prior-work)

[All 25 field systems](studies/001-eclipse-audit/docs/field-catalog.md#all-25-field-systems) · [Do they cluster?](studies/001-eclipse-audit/docs/field-study.md) · [How the nine were selected](studies/001-eclipse-audit/docs/methods.md) · [Reproduce the analysis](studies/001-eclipse-audit/docs/reproduce.md)

### Check the research files

With Python 3.12, run the integrity check from the repository root. It requires no third-party packages.

```sh
cd studies/001-eclipse-audit
python verify.py --integrity
```

## License and attribution

The original code and documentation use the [MIT License](LICENSE). Survey data and third-party material retain their respective terms. See the [archive credits and references](studies/001-eclipse-audit/docs/sources.md).
