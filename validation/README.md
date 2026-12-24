# Independent validation brief

This is a request for an independent statistical and clinical-biochemistry review of the IJMB ethanol threshold simulation manuscript and its analysis code. It does not assert that validation has already occurred. The reviewer should record the exact manuscript version, Git commit SHA, date, software environment and scope of work.

## Access and data boundaries

- The repository contains code only, not MIMIC-IV records, patient-level derivatives, local IQC/EQA files or generated result tables.
- The reviewer must obtain any restricted MIMIC-IV data under their own authorization. Do not email, upload or commit restricted records, including row-level derivatives, to GitHub.
- Local IQC/EQA inputs, if needed for numerical reproduction, must be accessed through an approved institutional route under the existing permissions. If access is unavailable, validate the model with disclosed aggregate parameters and explicitly mark that the original data were not checked.
- Keep all input data and generated outputs under the ignored `data/` and `results/` directories. Commit only review code and a report containing disclosure-cleared aggregate comparisons.

## Requested checks

1. Compare the manuscript's definitions, threshold units, serum-to-whole-blood conversion, signs of systematic offsets, precision and uncertainty assumptions with the code. Identify where measured database values are treated as assumed starting concentrations rather than reference truths.
2. Independently derive the two-level `SD(c) = sqrt(a² + b²c²)` model from the accepted IQC summaries; check pooling weights and the four threshold CVs. Check the module-specific reconstruction in `11_module_precision_audit.py`. State separately whether the IQC design supports any claim about ISO/TS 20914 Annex A.4 variance components.
3. Independently implement at least one one-sided threshold and one grey-zone or repeat-measurement scenario using a separate derivation or implementation (preferably a different language). Include false-positive, false-negative and indeterminate outcomes. Do not count simply rerunning the supplied scripts as independent verification.
4. Reproduce selected manuscript and supplementary table cells, including a near-threshold scenario and at least one FARS or MIMIC population result if independently authorized data are available. Compare absolute differences in percentage points, explain rounding and simulation error, and investigate any discrepancy before declaring agreement.
5. Review the random seed, Monte Carlo size, quadrature, convergence checks, reporting-resolution rule, censoring and sensitivity analyses. Distinguish checks of numerical correctness from scientific validity of scenario assumptions.
6. Read the main claims and limitations; flag interpretations that imply experimentally observed misclassification or patient-level validation. Report whether each major conclusion is supported by the verified calculations.

## Deliverables

- A dated report using `report_template.md`, including a table of checked cells, independent method, differences and unresolved issues.
- Separate independent code under `validation/` where feasible, without restricted inputs or generated row-level outputs.
- A clear verdict for each check: verified, discrepancy resolved, unresolved, or not assessed. Specify the limits of the review rather than a blanket endorsement.

The study author will review the findings and make any manuscript or code corrections. Add the completed report to GitHub only with the reviewer's agreement and after checking it for restricted data. A manuscript acknowledgement should describe the actual work performed; authorship is assessed separately if the contribution meets journal and ICMJE criteria.
