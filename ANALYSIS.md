# Methods and source data

**Author:** Sumit Ghosh

## Section 3 calculation check
Run `python3 checks/check_sideband_ratio.py` from the project root with Python 3.9 or later; no external packages are needed. I wrote this script to sum the red and blue responses independently over a grid of occupations, pulse durations, and detunings, including resonant saturation, while verifying the thermal probability cutoff and the ground-state limit. I express angular frequencies in units of the ground-state blue-sideband Rabi frequency and time in its inverse. This serves as an internal check of my equations rather than a comparison with experimental data.

## Section 4, axial thermometry

### Reproduction from the saved CSV

Use Python 3.12 in a virtual environment. From the project root, run

    python -m pip install -r requirements.txt
    python scripts/fig5.py

My script reads `data/digitized/fig5.csv` and writes `figures/fig5_spectra.pdf` and `figures/fig5_sensitivity.pdf`, along with two numerical tables in `data/processed`. The input CSV is digitized from published plot markers and does not contain the original laboratory shot records.

### Optional extraction from the original paper

    python scripts/extract_fig5.py /path/to/PhysRevA.85.043401.pdf
    python scripts/fig5.py

I wrote this extractor specifically for the APS vector edition of L. Slodička et al., Phys. Rev. A 85, 043401 (2012), DOI https://doi.org/10.1103/PhysRevA.85.043401, page 043401-3, Fig. 5(a,b), traces (i,ii). Running it replaces the digitized CSV. The paper PDF is not distributed in this repository, and other PDF editions or scans may have different coordinates or lack vector paths.

In `scripts/extract_fig5.py`, I select filled circular markers by panel and colour (dark for before cooling and bright for after), and independently fit linear maps from the bottom and left major ticks to -300 through 400 kHz and -0.1 through 0.5 excitation while excluding the published fit curves. `x_pt` and `y_pt` are PDF points from the top left. `frequency_kHz` is the horizontal coordinate shown in each panel with no fitted frequency translation (spacing is approximately 15 kHz). `excitation` is a signed dimensionless quantity after the authors' off-resonant carrier subtraction. `representative_sigma` is half the separation between the matching error-bar caps in calibrated excitation units, averaged per trace. I retain extra decimal places in the CSV to avoid intermediate rounding error.

### Interpreting the outputs

- `fig5_windows.csv` records area estimates and errors in kHz, ratios, thermal occupations, ground populations, one-sided conditional upper bounds, and unweighted outer-point statistics. I chose a nominal half-width of 200 kHz to include the broad shoulders; the `full` row spans the respective end markers of each trace. For all rows, the outer-point statistics refer to absolute frequency above 200 kHz. The alternative windows overlap and are therefore correlated.
- `fig5_baseline.csv` varies the subtracted red offset across one empirical outer-point SD on either side of zero, with the blue nuisance offset fixed at minus one SD, zero, or plus one SD (`low`, `nominal`, `high`). These labels identify the blue offset, not the ordering of the resulting occupations. I use these curves as stress tests: negative inferred occupations indicate incompatible subtraction assumptions or noise and are retained for diagnostics rather than implying a physical negative population.
- I do not apply any additional baseline subtraction in my primary estimate. The adjacent-window and baseline ranges are separate sensitivity checks and should not be added to the statistical error as independent Gaussian noise. In the nominal window, the saturated thermal model predicts a red/blue ratio of 0.03/1.03 for the published cooled mean. My overlaid red prediction evaluates this scaling on the observed blue series at its own local frequencies as a consistency check against the published estimate from the same spectra.
- My 95% upper limit solves a Gaussian difference test at a trial ratio, treating the representative errors as known. It is conditional on independent errors, no residual offset, thermal populations, and matched probes; unreported correlations, variations in experimental line shapes, or residual carrier excitation could shift it. The paper does not provide enough detail to recover the original estimator or a unique pulse shape from Fig. 5.
- The console output checks sensitivity to nominal frequencies and vertical-axis perturbations. The maximum residual of my affine tick fits is about 0.109 kHz horizontally and 0.00012 vertically; my chosen 0.0003 vertical perturbation is a scale check rather than a measured standard deviation.

## Section 5, radial thermometry

### Reproduction

From the project root, in a Python 3.12 environment, run

    python -m pip install -r requirements.txt
    python scripts/fig6.py
    python checks/check_radial_visibility.py

My `scripts/fig6.py` reads the included digitized CSVs and regenerates the two PDF figures along with `data/processed/fig6_summary.json`, `fig6_residuals.csv`, and `fig6_fringe.csv`. In `checks/check_radial_visibility.py`, I compare the Gaussian visibility factor against the product of thermal sums of harmonic-oscillator diagonal matrix elements exp(-z/2) L_n(z) for the two radial modes, where z is the squared product of the projected round-trip wavevector and zero-point width, testing my numerical implementation across nine occupations including zero.

### Data provenance and units

Source: Slodička et al., Phys. Rev. A 85, 043401 (2012), DOI https://doi.org/10.1103/PhysRevA.85.043401, page 043401-4, Fig. 6 and its inset. I digitized the CSVs from the published plot; the original laboratory records and their covariance matrix are unavailable, and the paper PDF is not redistributed here. To optionally regenerate the input CSVs from the same vector edition, run

    python scripts/extract_fig6.py /path/to/PhysRevA.85.043401.pdf

This replaces both digitized CSVs, after which `scripts/fig6.py` should be re-run. The PDF must preserve the APS vector paths; a different edition or rasterized scan may fail my geometry checks.

- `fig6.csv` holds six marker centres with occupation per mode and dimensionless visibility. Both standard errors are the half-spans of the published one-standard-deviation bars. Despite the printed percent sign, the ticks are fractional (so 0.90 represents 90%). I calibrate linear maps separately using six occupation ticks and eight visibility ticks, achieving maximum tick residuals of at most 0.0047 phonons and 0.000083 visibility, while excluding the published fit line.
- `fig6_inset.csv` holds 120 markers for the scan at about 16 phonons per radial mode (piezo drive in arbitrary units, counts per 100 ms), calibrated against seven bottom and four labelled right-axis ticks. In both files, `x_pt` and `y_pt` denote PDF points from the top left. Extra significant digits in my output files allow exact recomputation and do not imply experimental precision.
- I order the sinusoid coefficients as `B, D, E, kappa`, initializing the frequency from the strongest nonzero Fourier component before running unweighted least squares. My approximate visibility error uses the fitted covariance and linear error propagation assuming independent equal-variance residuals, so it does not capture drifts or count-dependent noise. Because the inset comes from the same experiment, I exclude it from the six-point fit.
- Frequencies are in cycles/s until I convert them to angular frequencies. In my visibility calculation, I use mass 138 u, 493 nm light, radial frequencies of 1.75 and 1.71 MHz, and two 45-degree projections. Equal occupation per mode is required to reduce the projected variance to a single occupation; a visibility measurement alone cannot separate the two individual mode occupations.
- My thermometry model fits one common contrast `C`, treating the six unknown true x coordinates as nuisance parameters constrained by their measurement errors. Treating Gaussian residuals on both axes as independent gives 12 coordinates minus 7 fitted quantities, or 5 degrees of freedom. I compute the one-standard-deviation interval from a unit increase in the profiled chi-square. The shaded contrast band excludes calibration or common-mode systematics. In the residual panel, I plot measured `V` minus the fitted curve at the measured occupation, with vertical error bars only, rotated for readability.
- I measure the highest-visibility point from its marker at 1.714 phonons per mode, whereas Section III of the paper quotes 1.1. In `fig6_summary.json`, I report the sensitivity to substituting 1.1, to ignoring horizontal errors, and to assuming equal radial frequencies. `V0` in the JSON is my calculated ground-state visibility V(0). The contrast before averaging over motion is not separately identifiable from residual micromotion.

## Section 6, Phoenix design study

In this section I model a single 137Ba+ ion at the 740 kHz axial design value, taking the stretched F=2, mF=+2 to F=4, mF=+4 quadrupole line as a candidate transition. The 1762 nm beam angles and carrier pi times are illustrative design choices; no Phoenix measurement data enter this section.

### Reproduction

From the project root with Python 3.12, run

    python -m pip install -r requirements.txt
    python scripts/phoenix.py
    python checks/check_phoenix.py

- I use `config/phoenix.json` to specify the ion mass in atomic mass units, vacuum wavelength in nm, axial frequency in kHz, beam angles relative to the mode axis in degrees, and carrier pi times in microseconds. The example angle should be included in the angle list, and the plot spans the smallest to largest carrier times. A perpendicular beam gives zero axial coupling and therefore no finite axial sideband pi time.
- My `scripts/phoenix.py` generates `figures/phoenix_timing.pdf` and `data/processed/phoenix_pi_times.csv`. Its second panel evaluates the isolated resonant pair with residual detuning relative to the shifted peak. The line label rounds the pulse duration to microseconds while my calculations retain full precision.
- I wrote `checks/check_phoenix.py` to independently construct the displacement operator and verify its n=1 to 0 matrix element against the n=0 carrier. It also propagates a square pulse through a rotating-frame Hamiltonian in frequency units, with diagonal blocks `f_z N` and `f_z N` minus laser detuning and lower-left coupling equal to half the bare carrier rate times `exp[i eta (a + a-dagger)]`. My peak search is local to the perturbative light shift, checks convergence with 8 and 12 oscillator states, and writes `data/processed/phoenix_check.json`. `P_unshifted` is the probability at laser frequency `f_carrier - f_z`, and a positive shift corresponds to a higher laser frequency. If the design inputs are changed, the corresponding numbers in my report must be updated manually.
- The Hamiltonian retains the off-resonant carrier and other axial sidebands of the selected pair. It assumes equal optical amplitude during calibration and sideband drive, stable spectator modes, coherent dynamics, no ambient heating, and an isolated pair of internal levels. The light shift estimates the carrier contribution only; additional hyperfine lines, polarization, noise, reset recoil, and other modes can affect a real measurement. A carrier time averaged over thermally occupied levels may also require a thermal fit before conversion.
- My reset analysis is a proposed control study. The EIT reference values are measured radial occupations after 2 ms, distinct from the fitted asymptote. References are listed in `references.bib` in my project report.

## Section 7, time-domain validation

Source: Lukáš Slodička, [Single ion – single photon interactions in free space](https://www.uibk.ac.at/files/share/1782735704/136511/), University of Innsbruck, 2013 (see [the university thesis index](https://www.uibk.ac.at/en/exphys/research/quantumoptics/publications/phd-theses/) if the PDF link changes), printed pp. 41 and 45–47; Figure 4.4 appears on PDF page 57 (printed p. 47). The original PDF is not included in this repository.

To repeat my optional extraction with the same PDF, run

    python scripts/extract_rabi.py /path/to/slodicka.pdf
    python scripts/rabi.py

Running the extraction replaces `data/digitized/fig44.csv`. The PDF copy I used has SHA-256 `54995872ca9fda825ac7da87d9b3555609a41c78bddba1ccd8bde855e737c75b`. My script selects the circular vector markers, ignores the smooth curves, and calibrates linearly against the five or seven bottom major ticks and six left major ticks per panel. `x_pt` and `y_pt` are PDF points from the upper left, `time` is in microseconds, and `excitation` is a probability. The first series contains 199 observations (2–200 µs) and the second contains 60 (10–600 µs); I retain a tiny negative value at zero as a calibration artifact.

In `scripts/rabi.py`, I fit the Section 3 resonant excitation probability using the convention sin²(Ωt/2). Because the n=0 blue-sideband frequency is in kHz and time is in µs, multiplying them includes a factor of 0.001. Each number-state response is weighted by the geometric thermal probability, and I truncate the series once the omitted tail weight is at most 1e-10 (checking convergence at 1e-13 at the primary fit). I fit the two traces separately without assuming equal drive power, and I compare against the cited reference occupations only after fitting.

My unweighted least-squares search starts from the twelve combinations of mean occupation 0.15, 3, or 12 and frequency 1, 2, 4, or 7 kHz, retaining the smallest residual sum of squares among converged runs within bounds of 0–40 phonons and 0.1–15 kHz. My main model uses an excitation scale from 0 to 1 with zero offset, and I include two sensitivity checks that either fix the scale to unity or allow a positive offset up to 0.1 with the scale free. I make no claim of a global optimum or calibrated statistical uncertainty: an empirical amplitude can absorb preparation, detection, and coherence effects whose physical cause cannot be separated from these curves alone, and the instrument response and pointwise experimental errors are unknown.

`data/processed/rabi_fits.json` records my three fits and residual checks, while the two `rabi_*.csv` files store pointwise excitation, fitted values, and signed residuals. Note that Figure 4.4(b) follows 7 ms of cooling whereas the PRA spectra in Section 4 follow 10 ms; because these are distinct preparations, comparing the two methods tests consistency at the level of the cooling trend.
