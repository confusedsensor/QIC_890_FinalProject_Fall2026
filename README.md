# Motional thermometry of a sideband-cooled barium ion

**Author:** Sumit Ghosh

This repository contains the analysis code, digitized datasets, validation scripts, and figures that I wrote for my PHYS 768 / QIC 890 final project at the University of Waterloo. In this codebase, I reconstruct two published 138Ba+ thermometers, test the thermal sideband model against blue-sideband Rabi oscillations, and predict a last-phonon pulse for a candidate 137Ba+ transition.

Section 8 of my report summarizes the results from Sections 4–6 and requires no additional calculations.

## Reproduce the analysis

Use Python 3.12. In a terminal at the project root, run

    python -m venv .venv

Activate with `.venv\Scripts\Activate.ps1` in Windows PowerShell or `source .venv/bin/activate` on Linux or macOS. Then run

    python -m pip install -r requirements.txt
    python reproduce.py

I structured the pipeline to run directly from the local CSV inputs, so it requires no source PDFs or internet connection once dependencies are installed. Running `reproduce.py` regenerates the plots and computed tables while leaving the digitized inputs unchanged. My optional PDF extraction scripts **do** replace their corresponding CSVs. See [ANALYSIS.md](ANALYSIS.md) for my notes on data provenance, exact commands, units, fit choices, and limitations.

| Report | Inputs and programs | Outputs |
|---|---|---|
| §3, sideband theory | checks/check_sideband_ratio.py | Thermal normalization, ground-state and 96 response checks |
| §4, axial spectra | fig5.csv and scripts/fig5.py | fig5_spectra.pdf, fig5_sensitivity.pdf, areas and baseline sweeps |
| §5, fluorescence | fig6.csv, fig6_inset.csv and scripts/fig6.py | fig6_fringe.pdf, fig6_visibility.pdf, fit statistics and residuals |
| §5, thermal phase | checks/check_radial_visibility.py | Nine oscillator-sum checks |
| §6, Phoenix | config/phoenix.json, scripts/phoenix.py and checks/check_phoenix.py | phoenix_timing.pdf, timing table and converged light-shift check |
| §7, blue-sideband traces | fig44.csv and scripts/rabi.py | rabi_validation.pdf, fitted parameters and residuals |

My digitized coordinates live in `data/digitized`, generated tables and fit summaries are written to `data/processed`, and vector PDF plots are saved in `figures`. Each analysis script can also be run independently from the project root. I developed and tested the code against the pinned package versions in `requirements.txt`.

## Reference results

Using the included digitized inputs, my analysis gives a cooled axial area ratio of approximately 0.0353 for ±200 kHz, a radial contrast of 0.914, and blue-sideband fits of 8.25 and 0.216 phonons. My 740 kHz Phoenix calculation predicts a 562 µs pulse at 45° for a 10 µs carrier calibration. These values combine literature reconstructions and illustrative design calculations; no original laboratory records are included.

No external data files are required to reproduce these results. I have documented all cited sources and the distinction between the two cooling durations in [ANALYSIS.md](ANALYSIS.md).
