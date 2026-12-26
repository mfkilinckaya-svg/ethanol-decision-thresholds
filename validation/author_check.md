# Author's check of selected results

This is a check by the study author. It is **not** an independent verification.

`author_check.py` was written by the author with guidance from Claude (Anthropic), separately from the study scripts. It was run on 26 December 2026. The local IQC tables that the script originally printed are not shown here.

| Result | Manuscript | This check |
| --- | ---: | ---: |
| Table 2, 20 mg/dL: CV / expanded U / including conversion (%) | 5.49 / 11.89 / 13.89 | 5.49 / 11.89 / 13.89 |
| Table 2, 50 mg/dL (%) | 2.66 / 6.99 / 10.03 | 2.66 / 6.99 / 10.03 |
| Table 2, 100 mg/dL (%) | 1.94 / 5.97 / 9.35 | 1.94 / 5.97 / 9.35 |
| Table 2, 120 mg/dL (%) | 1.85 / 5.86 / 9.28 | 1.85 / 5.86 / 9.28 |
| Model D, 126 mg/dL, threshold 120: false negatives (%) | 54.3 | 54.34 |
| Table S8, model D, 20 mg/dL, SD 1%: false positives / false negatives (%) | 8.9 / 33.1 | 8.90 / 33.06 |

The last two rows are simulations with 1,000,000 draws and no fixed seed.

Not checked here: MIMIC-IV results, EQA source values, repeat-testing strategies, guard bands and grey zones, and the remaining supplementary tables.
