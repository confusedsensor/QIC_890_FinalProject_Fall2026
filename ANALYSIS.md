# Methods and source data

## Section 3 calculation check
Run `python3 checks/check_sideband_ratio.py` from the project root with Python 3.9 or later. No packages are needed. The script sums the red and blue responses independently over a grid of occupations, pulse durations and detunings, including resonant saturation. It checks the thermal probability cutoff and the ground-state limit. Angular frequencies are expressed in units of the ground-state blue-sideband Rabi frequency, and time is expressed in its inverse. This checks the equations internally. It provides no comparison with experimental data.

## Section 4, axial thermometry

### Reproduction from the saved CSV

Use Python 3.12 in a virtual environment. From the extracted project root, run

    python -m pip install -r requirements.txt
    python scripts/fig5.py

The script reads data/digitized/fig5.csv and writes figures/fig5_spectra.pdf and figures/fig5_sensitivity.pdf, plus two numerical tables in data/processed. The input is derived from published points. It does not contain the laboratory shot records.

### Optional extraction from the original paper

    python scripts/extract_fig5.py /path/to/PhysRevA.85.043401.pdf
    python scripts/fig5.py

The extractor is specific to the APS vector edition of L. Slodička et al., Phys. Rev. A 85, 043401 (2012), DOI https://doi.org/10.1103/PhysRevA.85.043401, page 043401-3, Fig. 5(a,b), traces (i,ii). It replaces the digitized CSV. The PDF is not distributed here. Different PDF editions or scans may have different coordinates or no vector paths.

The script selects filled circular markers by panel and colour, using dark for before and bright for after. It independently fits linear maps from bottom and left major ticks to -300 through 400 kHz and -0.1 through 0.5 excitation. The fitted paths in the paper are excluded. x_pt and y_pt are PDF points from the top left. frequency_kHz is the horizontal coordinate shown in each panel, with no fitted frequency translation. The spacing is approximately 15 kHz. excitation is a signed dimensionless quantity after the authors' off-resonant carrier subtraction. representative_sigma is half the separation between the matching error-bar caps in calibrated excitation units. It is a trace average. Saving extra decimal places avoids rounding in subsequent operations.

### Interpreting the outputs

- fig5_windows.csv records area estimates and errors in kHz, ratios, thermal occupations, ground populations, one-sided conditional upper bounds and unweighted outer-point statistics. The nominal half-width is 200 kHz, chosen to include the broad shoulders. The full row spans the respective end markers of each trace. For all rows the outer-point statistics refer to absolute frequency above 200 kHz. The alternative windows overlap and are correlated.
- fig5_baseline.csv varies the subtracted red offset across one empirical outer-point SD on either side of zero. The blue nuisance offset is fixed at minus one SD, zero, or plus one SD (low, nominal, high). These identify the blue offset, not the order of the resulting occupations. The curves are stress tests. Negative inferred occupations indicate incompatible subtraction assumptions or noise and are retained for diagnosis. No physical negative population is implied.
- No additional subtraction is used in the primary estimate. The adjacent-window and baseline ranges are separate checks and should not be added to the statistical error as independent Gaussian noise. In the nominal window the saturated thermal model predicts a red/blue ratio of 0.03/1.03 for the published cooled mean. The overlaid red prediction uses the observed blue series at its own local frequencies. This is a consistency check against a published estimate from the same spectra.
- The 95% limit solves a Gaussian difference test at a trial ratio, treating the representative errors as known. It is conditional on independent errors, no residual offset, thermal populations and matched probes. Unreported correlations, variations in experimental line shapes, and any residual carrier signal could change it. The paper does not specify enough detail to recover the original estimator or a unique pulse shape from Fig. 5.
- Console output checks sensitivity to nominal frequencies and vertical axis perturbations. The maximum residual of the affine fits is about 0.109 kHz horizontally and 0.00012 vertically. The chosen 0.0003 vertical perturbation is a scale check, not a measured standard deviation.

## Section 5, radial thermometry

### Reproduction

From the extracted project root, in a Python 3.12 environment, run

    python -m pip install -r requirements.txt
    python scripts/fig6.py
    python checks/check_radial_visibility.py

The first script reads the included digitized CSVs and regenerates the two PDF figures, data/processed/fig6_summary.json, fig6_residuals.csv, and fig6_fringe.csv. The check compares the Gaussian visibility factor to the product of thermal sums of harmonic-oscillator diagonal matrix elements exp(-z/2) L_n(z) for the two radial modes. Here z is the squared product of the projected round-trip wavevector and zero-point width. It checks the numerical implementation at nine occupations, including zero.

### Data provenance and units

Slodička et al., Phys. Rev. A 85, 043401 (2012), DOI https://doi.org/10.1103/PhysRevA.85.043401, page 043401-4, Fig. 6 and its inset. The CSVs are derived from the published plot. The original laboratory records and their covariance matrix are unavailable here. The PDF is not redistributed. Optionally regenerate the input files from the same vector edition with

    python scripts/extract_fig6.py /path/to/PhysRevA.85.043401.pdf

This replaces both digitized CSVs. Re-run scripts/fig6.py afterwards. The PDF must preserve the APS vector paths. A different edition or a rasterized scan may fail the geometry checks.

- fig6.csv holds six marker centres, with occupation per mode and dimensionless visibility. Both standard errors in the file are the half-spans of the published one-standard-deviation bars. Despite the printed percent sign the ticks are fractional, so 0.90 represents 90%. Six occupation ticks and eight visibility ticks calibrate linear maps separately. The maximum tick residuals are 0.0047 phonons and 0.000083 visibility or less. The published fit line is excluded.
- fig6_inset.csv holds 120 markers for the scan at about 16 phonons per radial mode. Piezo drive is in arbitrary units and counts are per 100 ms. Tick calibrations use seven bottom and four labelled right-axis positions. In both files x_pt and y_pt denote PDF points from the top left. Significant digits in output files allow recomputation and do not imply experimental precision.
- The sinusoid coefficients are ordered B, D, E, kappa. The program uses the strongest nonzero Fourier component as an initial frequency, then unweighted least squares. Its approximate visibility error follows from the fitted covariance and linear propagation with independent equal-variance residuals. It does not account for drifts or count-dependent noise. The inset is part of the same experiment and is excluded from the six-point fit.
- Frequencies are in cycles/s until converted to angular frequencies. The visibility calculation uses mass 138 u, 493 nm light, 1.75 and 1.71 MHz, and two 45-degree projections. Equal occupation per mode is required to reduce the projected variance to one occupation. A visibility measurement alone cannot determine the two individual occupations.
- The thermometry model fits one common contrast C. The six unknown true x coordinates are nuisance quantities constrained by their measurement errors. Gaussian residuals on both axes are treated as independent, giving 12 coordinates minus 7 fitted quantities, or 5 degrees of freedom. The one-standard-deviation interval uses a unit increase of the profiled chi-square. The shaded contrast band excludes calibration or common-mode systematics. The residual panel displays measured V minus the fitted curve at measured occupation, with vertical errors only, rotated for readability.
- Measure the highest-visibility point from its marker at 1.714 phonons per mode. Section III of the paper quotes 1.1. The JSON reports the sensitivity to this substitution, to ignoring horizontal errors, and to assuming equal radial frequencies. V0 in the JSON is the calculated ground-state visibility V(0). The contrast before averaging over motion is not separately identifiable from residual micromotion.

## Section 6, Phoenix design study

This section uses a single 137Ba+ ion and the agreed 740 kHz axial design value. The stretched F=2, mF=+2 to F=4, mF=+4 quadrupole line is a candidate. The 1762 nm angles and carrier times are examples. No Phoenix measurement data enter this section.

### Reproduction

From the extracted project root with Python 3.12, use

    python -m pip install -r requirements.txt
    python scripts/phoenix.py
    python checks/check_phoenix.py

- config/phoenix.json sets mass in atomic mass units, vacuum wavelength in nm, axial frequency in kHz, angles relative to the mode axis in degrees and carrier times in microseconds. Include the example angle in the angle list. The plot spans the smallest to largest carrier times. A perpendicular beam gives zero axial coupling and no finite axial sideband pi time.
- scripts/phoenix.py generates figures/phoenix_timing.pdf and data/processed/phoenix_pi_times.csv. Its second panel uses the isolated, resonant pair with residual detuning relative to the shifted peak. The line label gives pulse duration rounded to microseconds. The calculations retain full precision.
- checks/check_phoenix.py independently constructs the displacement operator and verifies its n=1 to 0 matrix element against the n=0 carrier. It also propagates a square pulse through a rotating-frame Hamiltonian in frequency units, with diagonal blocks f_z N and f_z N minus laser detuning and lower-left coupling equal to half the bare carrier rate times exp[i eta (a + a-dagger)]. The peak search is local to the perturbative light shift. It checks convergence with 8 and 12 oscillator states and writes data/processed/phoenix_check.json. P_unshifted is the probability at laser frequency f_carrier minus f_z. A positive shift means a higher laser frequency. Changing the design inputs requires updating the numbers in the report manually.
- The Hamiltonian retains the off-resonant carrier and other axial sidebands of the selected pair. It assumes equal optical amplitude during calibration and sideband drive, stable spectator modes, coherent dynamics, no ambient heating, and one isolated pair of internal levels. The light shift is an estimate of the carrier contribution. Additional hyperfine lines, polarization, noise, reset recoil and other modes can affect the measured result. A carrier time averaged over thermally occupied levels may need a thermal fit before conversion.
- The reset analysis is a proposed control. The EIT reference values are measured radial occupations after 2 ms, distinct from the fitted asymptote. References are in references.bib.

## Section 7, time-domain validation

Lukáš Slodička, [Single ion – single photon interactions in free space](https://www.uibk.ac.at/files/share/1782735704/136511/), University of Innsbruck, 2013. See [the university thesis index](https://www.uibk.ac.at/en/exphys/research/quantumoptics/publications/phd-theses/) if the PDF link changes. The source is the 2013 thesis, printed pp. 41 and 45–47. Figure 4.4 appears on PDF page 57 (printed p. 47). The original PDF is excluded.

To repeat the optional extraction with the same PDF, run

    python scripts/extract_rabi.py /path/to/slodicka.pdf
    python scripts/rabi.py

The extraction replaces data/digitized/fig44.csv. The input PDF used here has SHA-256 54995872ca9fda825ac7da87d9b3555609a41c78bddba1ccd8bde855e737c75b. The script selects circular vector markers and ignores the smooth curves. Calibration is linear against the five or seven bottom major ticks and six left major ticks per panel. Coordinates x_pt and y_pt are PDF points from the upper left. The time column is in microseconds. The excitation column is a probability. The first series contains 199 observations (2–200 µs), the second 60 (10–600 µs). A tiny negative value at zero is retained as a calibration artifact.

The fit uses the Section 3 resonant excitation probability with the convention sin²(Ωt/2). The n=0 blue-sideband frequency is in kHz, so multiplying by time in µs requires a factor 0.001. Each number-state response is weighted by the geometric thermal probability. The series ends when its omitted weight is at most 1e-10. The sum is also evaluated at 1e-13 at the primary fit to check convergence. The traces are fitted separately and no assumption is made about equal drive power. The cited reference occupations are used only after fitting.

The unweighted least-squares search starts from the twelve combinations of mean occupation 0.15, 3 or 12 and frequency 1, 2, 4 or 7 kHz. The code retains the smallest residual sum of squares among converged runs. Search bounds are 0–40 phonons and 0.1–15 kHz. The main model uses an excitation scale from 0 to 1 and zero offset. Two sensitivity checks fix the scale to unity or allow a positive offset up to 0.1 with the scale free. No claim of a global optimum or calibrated statistical uncertainty is made. An empirical amplitude can absorb preparation, detection and coherence effects. Its physical cause is not identified from these curves. The instrument response and pointwise experimental errors are unknown.

The data/processed/rabi_fits.json file records the three fits and residual checks. The two rabi_*.csv files contain pointwise excitation, fitted values and signed residuals. Figure 4.4(b) uses 7 ms cooling, while the PRA spectra used in Section 4 follow 10 ms. These are distinct preparations. Comparisons across the two methods test consistency at the level of the cooling trend.
