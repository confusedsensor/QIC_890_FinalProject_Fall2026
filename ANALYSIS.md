# Methods and source data

## Section 3: Sideband ratio identity

    python checks/check_sideband_ratio.py

Uses only the Python standard library (Python 3.9+). The script sums the red and blue sideband responses independently over a grid of thermal occupations, pulse durations, and detunings (including resonant saturation), checking thermal probability normalization, truncation error, and the ground-state π-pulse limit. Angular frequencies are in units of the ground-state blue-sideband Rabi frequency and durations in its inverse.

## Section 4: Axial thermometry

### Analysis from digitized data

    python scripts/fig5.py

Reads `data/digitized/fig5.csv` and writes `figures/fig5_spectra.pdf`, `figures/fig5_sensitivity.pdf`, `data/processed/fig5_windows.csv`, and `data/processed/fig5_baseline.csv`.

### Optional PDF extraction

    python scripts/extract_fig5.py /path/to/PhysRevA.85.043401.pdf
    python scripts/fig5.py

Source: L. Slodička et al., Phys. Rev. A 85, 043401 (2012), DOI https://doi.org/10.1103/PhysRevA.85.043401, page 043401-3, Fig. 5(a,b), traces (i,ii). Requires the APS vector PDF edition.

`scripts/extract_fig5.py` selects the filled circular markers by panel and colour (dark for before cooling, bright for after), excluding the published fit curves, and fits separate linear calibrations from the bottom ticks (-300 to 400 kHz) and left ticks (-0.1 to 0.5 excitation). `x_pt` and `y_pt` are PDF coordinates from the top left; `frequency_kHz` uses the plotted horizontal coordinate directly (~15 kHz spacing); `excitation` is the dimensionless signal after off-resonant carrier subtraction; and `representative_sigma` is half the vertical error-bar cap separation per trace.

### Output details

- `fig5_windows.csv`: integrated areas and propagated uncertainties (kHz), area ratios `R`, inferred thermal occupations `nbar`, ground-state populations `P0`, one-sided 95% upper bounds, and unweighted outer-point statistics (`|f| > 200 kHz`). The nominal half-width is ±200 kHz to cover the broad wings; the `full` row spans the outermost markers of each trace.
- `fig5_baseline.csv`: baseline sensitivity sweep varying the subtracted red offset across ±1 outer-point SD around zero, with the blue offset fixed at -1 SD (`low`), 0 (`nominal`), or +1 SD (`high`). Unphysical negative values of `nbar` under large offsets are kept for plotting the sweep.
- The primary estimate applies no additional baseline subtraction, and the window and baseline sweeps are reported separately from the statistical uncertainty. In `fig5_spectra.pdf`, the overlaid red curve scales the observed cooled blue series by `0.03 / 1.03` (the saturated thermal ratio for the published mean occupation).
- The 95% upper bound solves a one-sided Gaussian difference test on `A_r - q A_b`, assuming independent, known representative errors, zero residual offset, and a thermal distribution.
- Console output prints sensitivity to substituting the exact nominal frequency grid and applying a ±0.0003 vertical offset (for comparison, the maximum affine tick-calibration residuals are ~0.109 kHz horizontally and ~0.00012 vertically).

## Section 5: Radial thermometry

### Analysis and oscillator-sum check

    python scripts/fig6.py
    python checks/check_radial_visibility.py

`scripts/fig6.py` reads `data/digitized/fig6.csv` and `data/digitized/fig6_inset.csv` and writes `figures/fig6_fringe.pdf`, `figures/fig6_visibility.pdf`, `data/processed/fig6_summary.json`, `fig6_residuals.csv`, and `fig6_fringe.csv`. `checks/check_radial_visibility.py` compares the closed-form Gaussian visibility factor against the product of thermal sums of harmonic-oscillator diagonal matrix elements `exp(-z/2) L_n(z)` for the two radial modes across nine occupations including zero, where `z` is the squared product of the projected round-trip wavevector and zero-point width.

### Data provenance and model details

Source: L. Slodička et al., Phys. Rev. A 85, 043401 (2012), DOI https://doi.org/10.1103/PhysRevA.85.043401, page 043401-4, Fig. 6 and inset. Optional regeneration from the APS vector PDF:

    python scripts/extract_fig6.py /path/to/PhysRevA.85.043401.pdf
    python scripts/fig6.py

- `fig6.csv`: six marker centres (mean occupation per radial mode and dimensionless visibility) with 1σ half-spans from the published error bars, excluding the published curve. Axis ticks are fractional (0.90 = 90%) and calibrated linearly from 6 horizontal and 8 vertical ticks (max tick residuals ≤ 0.0047 phonons and ≤ 0.000083 visibility).
- `fig6_inset.csv`: 120 markers from the fluorescence fringe scan near 16 phonons per radial mode (arbitrary piezo drive vs. counts per 100 ms), calibrated from 7 bottom and 4 labelled right-axis ticks.
- The inset sinusoidal fit orders parameters as `(B, D, E, kappa)`, initializing `kappa` from the dominant non-DC FFT peak before running unweighted least squares. The visibility uncertainty is propagated linearly from the fit covariance under homoscedastic independent residuals. The inset is analysed separately from the six-point visibility fit.
- The visibility exponent uses mass 138 u, wavelength 493 nm, radial frequencies 1.75 and 1.71 MHz, and two 45° projections, assuming equal mean occupation in both radial modes.
- The six-point fit estimates a single contrast parameter `C` while profiling out the six true occupations constrained by their horizontal error bars (12 coordinates, 7 parameters, 5 degrees of freedom). The 1σ interval corresponds to Δχ² = 1 of the profiled χ². The residual panel plots `V_measured - V_model(n_measured)` with vertical error bars.
- Digitizing the highest-visibility marker gives 1.714 phonons per mode, whereas Section III of the paper quotes 1.1. `fig6_summary.json` records sensitivity to substituting 1.1, fitting with vertical errors only, and taking degenerate radial frequencies, along with the ground-state visibility `V0 = V(0)`.

## Section 6: Phoenix 137Ba+ timing study

Models a single 137Ba+ ion at an axial frequency of 740 kHz on the candidate stretched quadrupole transition `F=2, mF=+2` to `F=4, mF=+4` at 1762 nm across illustrative beam angles and carrier π times.

### Analysis and off-resonant check

    python scripts/phoenix.py
    python checks/check_phoenix.py

- `config/phoenix.json` stores the ion mass (u), vacuum wavelength (nm), axial frequency (kHz), beam angles relative to the mode axis (deg), `example_angle_deg` (the highlighted angle from `angles_deg`), and carrier π times (µs). A 90° beam has zero axial Lamb–Dicke coupling and no finite axial sideband π time.
- `scripts/phoenix.py` writes `figures/phoenix_timing.pdf` and `data/processed/phoenix_pi_times.csv`. Panel (b) evaluates the isolated two-level resonant transfer probability versus residual detuning from the shifted resonance.
- `checks/check_phoenix.py` constructs the full displacement operator `exp[i eta (a + a-dagger)]` to check the `n=1 -> 0` coupling against the `n=0` carrier, then propagates a square pulse under the rotating-frame Hamiltonian in frequency units (diagonal blocks `f_z N` and `f_z N - delta`, coupling `(f_c / 2) exp[i eta (a + a-dagger)]`). It locates the peak transfer near the perturbative carrier AC Stark shift, checks truncation convergence between 8 and 12 Fock states, and writes `data/processed/phoenix_check.json`. `P_unshifted` is the transfer probability at `f_carrier - f_z`, with positive shift toward higher laser frequency.
- The Hamiltonian retains the off-resonant carrier and other axial sidebands for an isolated internal level pair under coherent evolution, assuming matched optical amplitude between carrier calibration and sideband drive, negligible heating, and stable spectator modes. It estimates the carrier light shift only and omits extra hyperfine couplings, polarization imperfections, and reset recoil.

## Section 7: Time-domain blue-sideband validation

Source: L. Slodička, *Single ion – single photon interactions in free space* (PhD thesis, University of Innsbruck, 2013), [PDF](https://www.uibk.ac.at/files/share/1782735704/136511/), pp. 41 and 45–47 (Fig. 4.4 on PDF p. 57, printed p. 47; SHA-256 `54995872ca9fda825ac7da87d9b3555609a41c78bddba1ccd8bde855e737c75b`).

### Analysis and optional extraction

    python scripts/extract_rabi.py /path/to/slodicka.pdf
    python scripts/rabi.py

`scripts/extract_rabi.py` selects the circular vector markers, ignores the fitted curves, and calibrates linearly from the bottom ticks (5 or 7) and left ticks (6) per panel, writing `data/digitized/fig44.csv` with 199 Doppler-cooled points (2–200 µs) and 60 sideband-cooled points (10–600 µs). A small negative value near zero from tick calibration is left unmodified.

`scripts/rabi.py` fits the resonant blue-sideband thermal sum using `sin²(Omega_n t / 2)` (with `Omega_b,0 / 2pi` in kHz and `t` in µs), truncating the geometric thermal distribution at tail weight ≤ 1e-10 and checking convergence at 1e-13. The two traces are fitted independently with multi-start unweighted least squares over 12 initial points (`nbar` in `{0.15, 3, 12}`, `f` in `{1, 2, 4, 7}` kHz) within `[0, 40]` phonons and `[0.1, 15]` kHz.

The primary fit includes a free contrast scale in `[0, 1]` with zero offset; two additional fits fix contrast to 1 or allow a free offset in `[0, 0.1]`. Because pointwise experimental error bars are not reported, the fits are unweighted, and the empirical contrast absorbs preparation, detection, and decoherence losses. `data/processed/rabi_fits.json` stores all three fit variants and truncation checks, and `rabi_doppler.csv` / `rabi_sideband.csv` store pointwise fits and residuals. Fig. 4.4(b) corresponds to 7 ms of sideband cooling, whereas the PRA spectra in Section 4 correspond to 10 ms.
