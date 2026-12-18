# A phase-linked optical double wave in the companion of PSR J1957+2516

**Private P2, revision 3 | A · E2 · [PHYS] for the signed optical measurement**

Gaia DR4 already reports the photometric frequency peak at 8.398181 cycles per day. At the position of PSR J1957+2516, its photometry gives a positive in-phase coefficient of 6.63 +/- 0.75 percent at twice the published orbital frequency of this 3.96 ms pulsar. The brighter star 1.30 arcsec away lacks the signal. ZTF blends them and recovers a 0.64 +/- 0.15 percent wave in the same orientation. The result links the faint optical source to the neutron star by its clock and favors strong tidal distortion. The proposed novelty is the signed measurement at the radio quadratures, its localization and diluted repeat. The neutron star is an active, previously identified radio pulsar. Existing identifications and the limits of the priority search are in [V0](V0.md).

![The two resolved Gaia stars and the unresolved ZTF pair](replay/orbital_wave.png)

## Revision record

The original manifest remains d07e83968fda64b52a1de05166417b7235874102f8868cb23cd422e080f05166. Revision 2 credits the archive frequency and prior astrometry, corrects the null randomization, enforces textual source and transit identifiers and reports counts before and after clipping. The original bundle is untouched. The test arose from [Jayasinghe's ellipsoidal hunt](https://skydex.org/hunts/ellipsoidal-compact-companions). The new grade follows the R1 review. There is no claim of adding a dormant neutron star to the census or of a uniquely tidal mechanism.

## What is measured

The epoch and frequency come from 151 published radio arrival times spanning MJD 55814 to 57001. [Stovall et al.](https://arxiv.org/abs/1608.08880) measured an ascending node at MJD 56407.8681189(6), period 0.2381447210(7) d and derivative 12(2) x 10^-12 s/s. We use their Table 1, preserved numerically in [radio.json](input/radio.json), and cross-check the ATNF record. The analysis uses the released timing solution. It does not refit individual radio pulses.

For n elapsed periods since the node, orbital phase is n - Pdot n^2/2. For angle u equal to 2 pi times that phase we fit C2 cos(2u) + S2 sin(2u) - H sin(u) + B cos(u) plus the nuisance terms below. Positive C2 gives maxima near the nodes and minima near conjunction. Direct symmetric heating would mainly contribute positive H and one broad maximum per orbit. Both fundamental terms and S2 remain free throughout. Errors use the sandwich covariance with all transits from the same barycentric day clustered together. All amplitudes in the table are parts per thousand of the respective median flux.

| Source | Usable observations | C2 | S2 | H |
|---|---:|---:|---:|---:|
| Gaia G at the pulsar | 140 | 66.32 +/- 7.47 | 12.02 +/- 7.69 | 6.06 +/- 6.71 |
| Bright neighbor in G | 184 | -0.36 +/- 0.77 | 0.28 +/- 1.06 | -1.62 +/- 0.96 |
| ZTF g and r combined | 2,298 | 6.37 +/- 1.47 | 2.33 +/- 1.32 | -0.95 +/- 2.24 |

The in-phase component is the claim. The combined fundamental is weak. Early Gaia transits give H = 16.27 +/- 5.29 ppt and scans with a projected separation above 0.8 arcsec give H = 15.39 +/- 5.62 ppt. Those overlapping subsets leave variable heating plausible. The phase errors condition on the radio solution. Only two retained target visits overlap its time span. Radio timing noise or orbital wander is outside those errors.

The raw period scan shows tension with a rigid optical profile. The second harmonic alone peaks 0.014 +/- 0.009 cycles after a node in G and 0.028 +/- 0.014 cycles in ZTF. A local scan with freely fitted phase favors period offsets of +0.18 s for Gaia and -0.18 s for sparse ZTF nights, with raw weighted chi-square differences of 24.2 and 4.8 against zero offset. These scans are descriptive and their ordinate ignores correlated scatter. The data do not establish an updated orbital period, perfect phase stability or a secular period derivative. Time-variable surface asymmetry or radio ephemeris wander remains possible. The fixed radio signal persists without extrapolating the small radio derivative.

## Selection and independence

The ATNF 2.9.0 screen contained 306 field binaries selected for an orbital period between 0.04 and 12 d or a short eccentric periastron timescale, with pulsar mass function below 2 solar. The two-arcsecond Gaia query gave 97 nearby sources for 80 pulsars. Four physical sets included uncertain counterparts, recent systems, known benchmarks and short-period spiders. Of 23 selected ascending-node targets, 22 had enough G data for an initial fit. One had only five transits. The provisional screening tables in [selection](selection/) retain those outcomes, including prior recoveries. The known flag records the presence of OPT in a catalogue association string, not a literature assessment.

J1957+2516 stood out with a provisional 70.2 +/- 7.0 ppt cosine using 143 transits before scan-angle terms and clustered errors. The final model uses a common quality convention for the target and neighbor. The 2,303 selected ZTF g and r exposures came from the larger cone around the blend after selecting the Gaia object. The initial small-cone ZTF call for this source timed out and supplied no selection measurement. Preliminary and final fits are part of the same investigation. The analysis is exploratory, without a preregistration or an external confirmation claim.

## Resolving the main alternatives

* **Position and blending.** The Gaia source 1834595731470345472 is 0.047 arcsec from the tabulated radio position before epoch propagation. Its RUWE is 0.995. All 140 retained astrometric transits have both blended and multipeak flags false. The nearest brighter source 1834595697110606976 has a 2.4045 mag advantage. The target therefore supplies 9.84 percent of their combined G flux. Simple two-star dilution gives 6.53 ppt. The observed ratio is 9.61 +/- 2.46 percent. Different passbands, seeing and a third star about 3.3 arcsec away limit this calculation to a scale check. The ZTF reference coordinates are centered near the neighbor. Only Gaia resolves the signal spatially.
* **Scan geometry.** We convert Gaia G transit times from barycentric TCB to TDB. Each star uses its own median-flux scale and an intercept plus sine and cosine of twice and four times the scan angle from the matching epoch astrometry. We require positive flux and errors, at least five G estimates and a finite scan angle. A 5 ppt uncertainty floor is added in quadrature. G gives 70.21 +/- 10.08 ppt without angular detrending, 64.70 +/- 6.05 with terms through order eight and 66.09 +/- 6.03 on 128 scans with projected separation above 0.8 arcsec. The complementary 12 scans are uninformative. Splitting at BJD TDB 2458000 gives 71.23 +/- 8.82 and 59.29 +/- 8.03 ppt. No retained G point was clipped.
* **Seeing and cadence.** We convert the ZTF UTC start to midpoint and apply the barycentric correction. We use unique clean g or r exposures brighter than 19.7 mag, errors 0.002 to 0.08 mag, chi below 3.5, absolute sharpness below 0.8, and a matched archive seeing value of 1 to 4.5 arcsec. The fit allows per-reference levels, cubic seeing terms, airmass and zero point, with a 10 ppt floor. A 4.2 scale cut is repeated with the larger of the reported error and the robust scatter, for at most four fits. The g and r coefficients separately are 6.86 +/- 2.39 and 6.34 +/- 1.67 ppt. The joint fit starts with 876 day groups and retains 874. ZTF observations extend through 2025-09-30 (MJD 60948). One night supplies 488 r points. Removing all days with more than five exposures leaves 1,592 input points, 1,587 after clipping, and 5.11 +/- 1.64 ppt. Omitting all ZTF nuisance trends gives 6.03 +/- 2.02 ppt and a larger sine term. These overlapping tests must not be added as independent detections.
* **Physical interpretation.** Pulsations already establish the neutron star. From the 0.283349 light-second projected orbit the verifier recovers a pulsar velocity semiamplitude of 25.94 km/s and f(M) = 0.00043069 solar, with the optical star in the numerator. This is consistent with the paper's 0.0004307. No optical radial velocities were inferred. For an illustrative 1.4 solar pulsar at 70 degrees, the radio mass function gives a 0.106 solar companion in a separation of 1.853 solar radii. Its Eggleton lobe radius is 0.353 solar. With a leading ellipsoidal coefficient of 1.3, the observed wave would require a radius of 0.303 solar, or a filling fraction of 0.86. For a 0.03 solar radius compact star this model gives under 0.11 ppt across the tabulated grid. The large size implied by the tide is compatible with an extended spider companion. Leading-order tides near lobe filling are only illustrative. There is no unique radius, inclination or mass fit. A synchronized spotted surface could contribute to the double wave, and the poor parallax and missing resolved Gaia color preclude a precise luminosity test.

![Localization, scan comparison, null and clock sensitivity](replay/diagnostics.png)

## Accounting

The target loses two of 143 G transits to the five-CCD cut and one to the scan-angle requirement. The brighter star loses one of 185 to the angle requirement. The ZTF cone has 3,153 rows, 2,826 in g/r, 2,582 with clean flags, 2,446 after the error cut and 2,319 after chi. The shape, magnitude, unique-exposure and metadata matches preserve that count. The seeing cut leaves 2,303. The fit clips five g observations.

| Series | Rows before and after clipping | Days before and after clipping |
|---|---:|---:|
| Faint Gaia counterpart | 140 / 140 | 58 / 58 |
| Bright Gaia neighbor | 184 / 184 | 70 / 70 |
| ZTF g | 769 / 764 | 659 / 654 |
| ZTF r | 1,534 / 1,534 | 695 / 695 |
| Joint ZTF | 2,303 / 2,298 | 876 / 874 |

## Controls and replay

The brighter neighbor is the direct empirical control and uses the same estimator. The phase null keeps the observed fluxes, actual intraday sequences, uncertainties and scan terms while randomizing the radio phase once per original observing day. Revision 2 adds the offset only to the argument of the sine and cosine terms. Time stamps and the day labels used to estimate covariance stay fixed. In 1,999 realizations none matched the positive C2 divided by its clustered error of 8.88. The largest statistic was 4.49. The plus-one resolution is 0.0005 for one target. A factor of 22 gives 0.011 as a scale for the usable G screen. This is not a survey-wide false-alarm measurement. A matched 60 ppt injection into day-sign-randomized residuals with baseline and fundamental restored recovers 60.04 +/- 6.57 ppt.

The dots in the first panel include individual G observations with errors below 100 ppt. The bins show weighted means and empirical scatter errors for illustration. All fits use individual exposures. [Results](replay/summary.json), [sensitivity](replay/sensitivity.csv), [unbinned values](replay/epochs.csv), [physical scenarios](replay/roche.csv) and [input provenance](input/sources.json) accompany the figures. Delta chi-square curves use unclipped data, each relative to its own minimum. Panel D shows the central +/- 0.72 s as a local zoom. Full scan values through +/- 2.2 s are in replay/clock.csv.

For an offline run copy input and verify_offline.py alone into an empty directory. Use CPython 3.12.0, NumPy 2.3.5, pandas 3.1.2, SciPy 1.18.0, PyERFA 2.0.1.5 and Matplotlib 3.10.8. Pre-create any custom XDG_CONFIG_HOME, XDG_CACHE_HOME and MPLCONFIGDIR. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1, PYTHONHASHSEED to 0, and run the virtual environment's python.exe -B -W error::RuntimeWarning verify_offline.py. Both [cold replays](COLD_REPLAY.json) regenerated all nine products with identical hashes, exit zero and zero stderr. Both PNGs were inspected. SHA256SUMS.txt covers all other files.

## Revision 3

The revision 2 referee requested explicit source checks before the Gaia join. The verifier now rejects an empty table or a mismatched or missing source identifier in either epoch file, for each star, before any cuts or join. The independent referee confirmed that all 658 original rows had the correct identifier. The inputs, priority cut, phase model, controls and figures are unchanged. The two new cold runs reproduce nine of nine revision 2 output files byte for byte.
