# Motional thermometry of a sideband-cooled barium ion

Analysis for Sumit Ghosh's PHYS 768 / QIC 890 final project at the University of Waterloo. The calculations reconstruct two published 138Ba+ thermometers, test the model against blue-sideband Rabi oscillations and predict a last-phonon pulse for a candidate 137Ba+ transition.

Section 8 summarizes the results from Sections 4–6 and requires no additional calculations.

## Reproduce the analysis

Use Python 3.12. In a terminal at the project root, run

    python -m venv .venv

Activate with `.venv\Scripts\Activate.ps1` in Windows PowerShell or `source .venv/bin/activate` on Linux or macOS. Then run

    python -m pip install -r requirements.txt
    python reproduce.py

The analysis uses local CSV inputs. It needs no source PDFs or internet connection after dependencies are installed. It overwrites plots and computed tables but leaves the digitized inputs unchanged. The optional extraction scripts **do** replace their corresponding CSVs. See [ANALYSIS.md](ANALYSIS.md) for provenance, exact commands, units, fit choices and limitations.

| Report | Inputs and programs | Outputs |
|---|---|---|
| §3, sideband theory | checks/check_sideband_ratio.py | Thermal normalization, ground-state and 96 response checks |
| §4, axial spectra | fig5.csv and scripts/fig5.py | fig5_spectra.pdf, fig5_sensitivity.pdf, areas and baseline sweeps |
| §5, fluorescence | fig6.csv, fig6_inset.csv and scripts/fig6.py | fig6_fringe.pdf, fig6_visibility.pdf, fit statistics and residuals |
| §5, thermal phase | checks/check_radial_visibility.py | Nine oscillator-sum checks |
| §6, Phoenix | config/phoenix.json, scripts/phoenix.py and checks/check_phoenix.py | phoenix_timing.pdf, timing table and converged light-shift check |
| §7, blue-sideband traces | fig44.csv and scripts/rabi.py | rabi_validation.pdf, fitted parameters and residuals |

Digitized coordinates live in data/digitized. Generated tables and fit summaries are in data/processed, and vector PDF plots are in figures. Each analysis script can also be run separately from the project root. The code targets the pinned versions in requirements.txt.

## Reference results

Using the supplied inputs, the cooled axial area ratio is approximately 0.0353 for ±200 kHz, the radial contrast is 0.914, and the two blue-sideband fits give 8.25 and 0.216 phonons. The 740 kHz Phoenix example predicts a 562 µs pulse at 45° for a 10 µs carrier calibration. These values combine reconstructions and illustrative calculations. No original laboratory records are included.

No external data files are required to reproduce it. All cited sources and the distinction between the two cooling durations are documented in [ANALYSIS.md](ANALYSIS.md).
