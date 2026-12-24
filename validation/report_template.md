# Independent validation report — template

**Reviewer:** [name and affiliation, if agreed for disclosure]  
**Relevant expertise:** [training or experience in statistics, data analysis or programming]  
**Date:** [YYYY-MM-DD, date the check was performed]  
**Manuscript version:** [filename/version/date]  
**Repository commit SHA:** [full SHA]  
**Environment:** [language, versions, operating system, packages]  
**AI tools used:** [none, or tool name, what it did, and how the reviewer checked its output]  
**Inputs available:** [code; aggregate IQC/EQA; FARS; independently authorized MIMIC-IV; other]  
**Restricted data disclosure check:** [confirm no restricted rows, identifiers or local reports in this report or proposed commit]

## Scope and independent method

[What was reviewed, what was independently rederived or reimplemented, and what was merely rerun. State unavailable inputs.]

## Numerical comparison

| Claim/table cell and scenario | Manuscript or original code | Independent result | Difference (pp or stated unit) | Method and interpretation | Status |
| --- | ---: | ---: | ---: | --- | --- |
| [example: CV at 50 mg/dL] | | | | | Not assessed |
| [example: FP at a chosen threshold] | | | | | Not assessed |
| [example: grey-zone indeterminate share] | | | | | Not assessed |

## Model and interpretation review

- Units and conversion factors: [finding]
- IQC pooling and module variation: [finding]
- EQA offset and uncertainty assumptions: [finding]
- Measured starting values and simulated truth: [finding]
- Rounding, censoring, Monte Carlo uncertainty and convergence: [finding]
- Support for main conclusions: [finding]

## Discrepancies and limitations

[For each issue, state location, magnitude, likely cause, requested correction and whether resolved. Say explicitly if full reproduction was impossible because restricted inputs were unavailable.]

## Overall conclusion

[Describe exactly which results were independently verified and which were not. No blanket approval when checks remain incomplete.]

**Reviewer approval to publish this report and listed review code in the repository:** [yes/no; date]  
**Reviewer approval to be named in the manuscript acknowledgement:** [yes/no; preferred name]
