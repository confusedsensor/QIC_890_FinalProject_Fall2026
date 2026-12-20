# Motional thermometry of a sideband-cooled barium ion

Analysis code, digitized datasets, numerical checks, and figures for the PHYS 768 / QIC 890 final project at the University of Waterloo. The scripts reconstruct two published 138Ba+ motional thermometers, fit blue-sideband Rabi oscillations, and compute red-sideband pulse durations for a candidate 137Ba+ transition.

## Usage

Requires Python 3.12+ (tested with the pinned versions in `requirements.txt`):

    python -m venv .venv

Activate with `.venv\Scripts\Activate.ps1` (PowerShell) or `source .venv/bin/activate` (Linux/macOS), then run:

    python -m pip install -r requirements.txt
    python reproduce.py

`reproduce.py` runs from the CSV files in `data/digitized/`, writing tables and fit summaries to `data/processed/` and vector PDF plots to `figures/`. Each script can also be run individually from the project root. The optional extraction scripts (`scripts/extract_*.py`) regenerate the CSVs in `data/digitized/` directly from the source PDFs. See [ANALYSIS.md](ANALYSIS.md) for data sources, units, and modeling details.

| Section | Inputs and scripts | Outputs |
|---|---|---|
| §3, sideband ratio | `checks/check_sideband_ratio.py` | Thermal normalization, ground-state, and 96-case ratio checks |
| §4, axial spectra | `fig5.csv`, `scripts/fig5.py` | `fig5_spectra.pdf`, `fig5_sensitivity.pdf`, window and baseline tables |
| §5, radial visibility | `fig6.csv`, `fig6_inset.csv`, `scripts/fig6.py` | `fig6_fringe.pdf`, `fig6_visibility.pdf`, fit summary and residuals |
| §5, thermal phase | `checks/check_radial_visibility.py` | Nine harmonic-oscillator sum checks |
| §6, Phoenix timing | `config/phoenix.json`, `scripts/phoenix.py`, `checks/check_phoenix.py` | `phoenix_timing.pdf`, timing table, and light-shift calculation |
| §7, blue-sideband Rabi | `fig44.csv`, `scripts/rabi.py` | `rabi_validation.pdf`, fitted parameters, and residuals |

## Summary of results

From the digitized datasets, the cooled axial sideband area ratio is 0.0353 (±200 kHz window), the fitted radial contrast is 0.914, and the blue-sideband Rabi fits yield 8.25 (Doppler-cooled) and 0.216 (sideband-cooled) mean phonons. For the 740 kHz axial Phoenix example at 45° with a 10 µs carrier π time, the predicted red-sideband π time is 562 µs.
