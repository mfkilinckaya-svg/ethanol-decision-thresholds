# Ethanol threshold classification simulation

Analysis code accompanying the manuscript “Analytical variation and systematic offsets in ethanol classification at decision thresholds: a simulation study”.

This repository contains the original analysis scripts, with the project root changed from a fixed user home directory to the repository directory. It also contains an additional module-level IQC audit. The scripts are research code and the decision rules are illustrative; they do not establish observed misclassification rates or legal reporting rules.

## Thresholds and run order

Decision thresholds are whole blood 20, 50, 100 and 120 mg/dL. Internally they are stored in g/kg (mg/dL ÷ 105.5). Run `python run_all.py` after placing the local inputs in `data/`. `scripts/12_additional_sensitivity.py` contains the analyses added during peer review.

## Data access

**No MIMIC-IV records, patient-level data, local IQC/EQA records, or derived record-level files are distributed here.** MIMIC-IV requires individual PhysioNet credentialing and adherence to its data-use agreement. FARS is available from NHTSA. The local IQC and EQA inputs require separate permissions. Do not commit any data files. The `.gitignore` excludes the entire `data/` and `results/` directories as well as common data formats.

The original project used locally prepared inputs with the following paths relative to this repository:

- `data/Hjelset/IQC_lot_statistics.csv` — summary IQC statistics by instrument, control, lot and acceptance status; no patient data.
- `data/EQA/eqa_deviations.csv` — EQA peer-group deviations (columns: `year,round,sample,deviation_pct,peer_group_cv_pct,peer_group_n`). Not distributed; only summary values appear in the manuscript.
- `data/MIMIC_IV/ethanol_clean.csv`, `ethanol_numeric_only.csv` and `ethanol_first_per_patient.csv` — restricted local MIMIC-IV derivatives. These must remain outside GitHub.
- `data/FARS/fars_ethanol_clean.csv` — locally prepared FARS input.

Some scripts depend on outputs from earlier scripts. Inspect each input and output constant at the top of a script before running it. Run them only on a computer where you are authorised to hold the restricted files. The original analysis used Python 3.14.7 and NumPy 2.5.5.

## AI assistance and restricted data

The author confirms that no MIMIC-IV data were transferred to ChatGPT. MIMIC-IV extraction and analysis were run by the author in a terminal. ChatGPT assisted with generic analysis-code development and manuscript editing. This statement records the author's account of the workflow; it is not an independent audit of data transfers. No independent verification has been done yet. [validation/README.md](validation/README.md) describes what such a review should cover. A check by the author himself is in [validation/author_check.md](validation/author_check.md).

## Precision and module audit

`scripts/01_precision_model.py` uses the six accepted `instrument = ALL` lot summaries. This combines measurements from two cobas c703 modules within each lot. The added `scripts/11_module_precision_audit.py` reads the same local summary and reconstructs the combined sum of squares as the sum of within-module and between-module components. Run locally:

```bash
python3 scripts/11_module_precision_audit.py
```

The module audit writes `results/tables/module_precision_audit.csv`, which is ignored by Git. Its two-level model is `SD(c) = sqrt(a² + b²c²)`, with `c` and `a` in mmol/L and `b` dimensionless. These descriptive module comparisons do not by themselves establish complete conformity with ISO/TS 20914 Annex A.4. In particular, lot, calibration and time effects need a justified variance-component design.

## Numerical checks

The original scripts include quadrature refinement (`08b`), Monte Carlo convergence (`08d`), source decomposition (`09a`), population decomposition (`09b`), and final structural validation (`09d`). These are internal checks of numerical implementation. The author's own check in `validation/author_check.py` is also not independent. An independent expert review is a separate step and has not been done.

## Code inventory

Scripts `01`–`08` develop precision, EQA scenarios, matrix conversion, empirical simulations, strategies and sensitivity analyses. Scripts `09a`–`09d` audit source contributions and numerical convergence. Script `10` assesses one-sided guards. Script `11` adds module-specific IQC decomposition. Script `12` adds the analyses requested during peer review.

## Limitations

The empirical starting concentrations were measured values, not independent reference values. The EQA-derived fixed shift is a hypothetical scenario, not an established patient-sample bias. The 20 mg/dL precision estimate is extrapolated below the lowest local IQC level. The matrix of individual MIMIC-IV ethanol results could not be confirmed. The code requires locally authorised source inputs for a full reproduction of the published results.
