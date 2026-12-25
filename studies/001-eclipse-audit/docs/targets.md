# Three targeted eclipsing systems

[Study overview](../README.md) · [Coordinates and motions](../catalog/field-25.csv) · [Timing measurements](../catalog/timing-pair.csv)

The source of a ZTF alert, [TIC 761405666](#tic-761405666), shows a repeating 19-day eclipse pattern. Four surveys support a 7.29-day cycle for [TIC 235338359](#tic-235338359). For [TIC 235491057](#tic-235491057), previously flagged as a possible spectroscopic binary, the proposed eclipse cycle lasts 21.25 days.

| TIC | Period in days | A epoch | B offset in days | Fit |
|---|---:|---:|---:|---|
| [761405666](#tic-761405666) | 19.005155 | 2459217.80868 | −7.75242 | Joint ZTF and TESS |
| [235338359](#tic-235338359) | 7.285707 | 2459503.01120 | +3.06023 | ZTF |
| [235491057](#tic-235491057) | 21.253131 | 2459202.87021 | −5.71876 | ZTF |

A and B label the two minima. A defines cycle zero. The epoch is a heliocentric Julian date in UTC. Add an integer number of periods to predict A. Add the signed B offset to predict the nearest corresponding B. Rounded values here are for orientation. Use the linked tables for computations.

## TIC 761405666

**[December 9 follow-up](dec09.md)** / Both TESS reductions show dimming at the expected time. Nearby stars share the same pixels. The snapshot ends before the December 21 forecast.

Gaia DR4 3159024930987511168 · RA 103.26111342° · Dec +10.63303981°

The joint period is **19.005155 ± 0.000090 days**. The two minima have durations of about 5.35 and 3.74 hours. The fit uses 116 selected ZTF samples and 1,844 TESS cadences around the minima. The uncertainty comes from omitting each of 56 observing blocks in turn. A common timing model allows separate amplitudes in the two instruments. The fitted B phase of 0.592 differs from half an orbit, which favors an eccentric interpretation.

![Joint timing fit with independent image and phase checks](../figures/joint-fit.png)

The source had already produced the alert ZTF20aaixazm. The candidate result is the recurring eclipse pattern. ZTF difference images and aperture checks help localize the loss of light. A single exposure can be affected by blending or poor image subtraction. The [finder chart](../figures/finder.png) and [position checks](../figures/source-checks.png) show the local field.

[Joint fits](../evidence/targets/761405666/fits.csv) · [Delete-one-block fits](../evidence/targets/761405666/omit_one.csv) · [Predicted windows](../results/next-eclipses.csv)

The prediction table is a dated forecast for December 2026 through May 2027. It contains no measurements of those future events. Its bounds allow time for coverage of the eclipses and baseline. Ephemeris drift and timing systematics may exceed the formal errors.

## TIC 235338359

Gaia DR4 3158318911382487424 · RA 103.41640225° · Dec +9.40958316°

ZTF gives **7.285707 days** and the separately fitted TESS centers give 7.285729 days. The second dip occurs at phase 0.420. Pan-STARRS and Gaia provide earlier or independent samples of the proposed curve. The sparse measurements are useful as timing checks. They cannot establish a period by themselves.

![ZTF and TESS profiles, Gaia visits and Pan-STARRS measurements for TIC 235338359](../figures/four-survey.png)

[ZTF series](../evidence/targets/northphot.csv) · [TESS centers](../evidence/targets/northevents.csv) · [Gaia visits](../evidence/targets/northvisits.csv)

## TIC 235491057

Gaia DR4 3157252312084503936 · RA 104.21838523° · Dec +8.27018347°

Gaia-ESO already flags multiplicity. The proposed contribution is a **21.253131-day eclipse ephemeris**. The second minimum occurs at phase 0.731. Its duration differs from the first. These two features favor appreciable eccentricity. The TESS timing fit gives 21.253168 days.

![Eclipse profiles and two spectral cross-correlation functions for TIC 235491057](../figures/spectroscopic-orbit.png)

Two archived spectra show changes in the spacing of the cross-correlation peaks. The full-spectrum separation decreases from about 73 to 49 km/s. The peak separation depends on the wavelength region used. Two epochs cannot determine an independent velocity orbit or stellar masses. The [spectral diagnostics](../evidence/targets/sb2_checks.csv) and [correlation curves](../evidence/targets/ccf.csv) are supplementary evidence.

[ZTF series](../evidence/targets/southphot.csv) · [TESS centers](../evidence/targets/southevents.csv) · [Gaia visits](../evidence/targets/southvisits.csv)

## Could the stars be related?

Their parallaxes overlap within the errors, but their sky motions differ. In a simulated comparison using local controls matched in color and parallax, 23,667 of 100,000 triples had an equal or smaller proper-motion spread. The apparent distance agreement deserves caution because the stars were selected in the same field.

Among 953 common exposures, three sampled overlapping predicted eclipse windows. Varying the three starting phases independently while keeping the actual observing schedule fixed produced at least three overlaps in **39,740 of 100,000 trials**. The timing provides no persuasive evidence of synchronization. Common membership in a broad Galactic population remains possible.

![Relative motions, simultaneous exposure checks and simulated eclipse overlaps](../figures/association.png)

[Pairwise comparisons](../evidence/association/pairwise.csv) · [Matched triples](../evidence/association/matched_triples.csv) · [Simulated overlaps](../evidence/association/phase_test.csv)
