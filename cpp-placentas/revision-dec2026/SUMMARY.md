# December 2026 revision: what changed and what did not

All estimates are aRRs (95% CI) from the 9-covariate modified Poisson GEE model with stabilized censoring weights, pooled over 50 imputations with Rubin's rules. All models use 700 definite IH cases among 40,700 examined infants unless a row says otherwise.

## Starting point

The current pipeline reproduces manuscript v6.6 exactly (`baseline_reproduction.csv`): 45,268 pregnancies, 40,700 examined, 700 cases. MVM only 1.09 (0.90, 1.32). AI only 1.05 (0.85, 1.30). Both 1.36 (1.04, 1.77).

## Files

| Task | Script | Output |
|---|---|---|
| Baseline check | 86 | `baseline_reproduction.csv` |
| 1. Pipeline questions | 85 | `task1_pipeline_questions.csv` |
| 2. Gestational age check | 76 | `task2_ga_distribution.csv`, `task2_ga_counts.csv`, `task2_ga_pipeline.csv` |
| 3. Cleaned gestational age, no BMI, diabetes or chronic hypertension | 87, 89, 90 | `task3_before_after.csv`, `task3_table1.csv`, `task3_etable1.csv`, `task3_table1_smd_detail.csv` |
| 4. Censoring weights | 91 | `task4_weight_summary.csv`, `task4_estimates.csv`, `task4_diagnostics.csv` |
| 5. Preterm sensitivity analyses | 92 | `task5_preterm.csv` |
| 6. Boston | 93 | `task6_boston.csv` |
| 7. Placental record table | 84 | `task7_placental_record.csv` |

## What did not change

**Task 3.** Gestational age was cleaned with the script 75 rule, using a cutoff of over 44 weeks. This set 1,507 values to missing among the 40,700 examined. Preterm birth and SGA were rebuilt from the cleaned values. Pre-pregnancy BMI, diabetes and chronic hypertension were removed from the imputation model, the weights and Table 1. Imputation was then rerun with the same seeds and settings. The outcome is still imputed and then discarded.

- The new imputation really is different. For example, about 64% of the imputed income values changed.
- Yet every model estimate in the paper is identical to two decimals, with one exception. The upper CI for "both" in eTable 5 (definite or suspect IH) moved from 1.61 to 1.62.
- Table 2, the RERI, AP and ratio of RRs, and eTables 2 to 6 need no new numbers.
- The only changes are in Table 1. Preterm birth and SGA percentages shift by 0.2 percentage points or less, and the denominators fall because cleaned values are now missing.

**Sensitivity B** (live births only, survival weights times examination weights) gives "both" 1.35 (1.04, 1.76).

**Task 5.**
- Restricting to term births (Sensitivity C, 595 cases / 34,033 infants) gives "both" 1.33 (0.99, 1.78).
- Adding gestational age to the outcome model (Sensitivity D, 678 cases / 38,994 infants) gives 1.39 (1.07, 1.82).
- For comparison, the primary model in the same 38,994 infants gives 1.42 (1.09, 1.85).
- Neither preterm birth nor gestational age explains the association.

## Task 4: censoring weights

| Exposure | Primary | Sensitivity A, splines | Sensitivity A, linear | Sensitivity A2, splines truncated 1st/99th | Sensitivity B |
|---|---|---|---|---|---|
| MVM only | 1.09 (0.90, 1.32) | 1.11 (0.91, 1.35) | 1.12 (0.92, 1.36) | 1.11 (0.91, 1.35) | 1.09 (0.89, 1.32) |
| AI only | 1.05 (0.85, 1.30) | 1.08 (0.87, 1.35) | 1.06 (0.86, 1.31) | 1.06 (0.85, 1.31) | 1.05 (0.85, 1.30) |
| Both | 1.36 (1.04, 1.77) | 1.63 (1.20, 2.23) | 1.49 (1.13, 1.98) | 1.41 (1.08, 1.84) | 1.35 (1.04, 1.76) |

Sensitivity A needs gestational age and birthweight to be imputed, so it uses a second imputation. To check that the imputation itself does not move the estimates, the primary weights were applied to that second imputation. They give exactly the primary estimates. Any difference in the table above therefore comes from the weight model alone.

**Weight distribution** among the 40,700 examined infants, pooled over imputations:

| Weights | Mean | SD | Max | 99th percentile | Weights above 5 per imputation | Weights above 10 per imputation |
|---|---|---|---|---|---|---|
| Primary | 1.00 | 0.07 | 1.88 | 1.24 | 0 | 0 |
| A, splines | 1.00 | 0.17 | 10.55 | 1.48 | 9 to 11 | 0 to 1 |
| A, linear | 1.00 | 0.12 | 5.44 | 1.43 | 1 to 2 | 0 |
| A2, truncated | 0.99 | 0.08 | 1.48 | 1.47 | 0 | 0 |
| B | 1.00 | 0.06 | 1.68 | 1.20 | 0 | 0 |

**Diagnostics.** These are predicted probabilities of being examined, by gestational age group, in all 45,268 pregnancies. Under the primary model, every group has a minimum of 0.51 or more, so nothing is flagged. Under Sensitivity A, three groups have a minimum under 0.05 and are flagged.

| Model | Gestational age | Mean predicted probability | Minimum | Flagged |
|---|---|---|---|---|
| A, splines | Under 28 weeks | 0.21 | 0.008 | Yes |
| A, splines | 28 to 31 weeks | 0.66 | 0.024 | Yes |
| A, splines | 32 to 36 weeks | 0.86 | 0.044 | Yes |
| A, linear | Under 28 weeks | 0.36 | 0.040 | Yes |

**Do splines and linear terms differ?** Yes. The splines give more variable weights (SD 0.17 vs 0.12, maximum 10.6 vs 5.4) and a larger estimate for "both" (1.63 vs 1.49). The estimates for MVM only and AI only barely differ.

**Plain verdict: the Sensitivity A weights look unstable, not extreme.**

- By the usual summaries the weights look acceptable. The mean is 1.00, the 99th percentile is under 1.5, and no weight exceeds 20.
- But the estimate for "both" depends on a handful of infants. Roughly 10 infants per imputation have weights above 5, and they move the estimate from 1.36 to 1.63.
- Trimming the top and bottom 1% brings it back to 1.41. Switching from splines to linear terms gives 1.49.
- An estimate that moves this much with the functional form and with truncation is not stable.
- The cause is a positivity problem. Most very preterm infants died before 12 months, so the model predicts near-zero probabilities of being examined (as low as 0.008 under 28 weeks).
- The few very preterm survivors then stand in for the many who died. Death is a competing event, not loss to follow-up, so this extrapolation is hard to defend.

**Recommendation.** Keep Sensitivity A as a sensitivity analysis, not the primary analysis. Report A and A2 together. Note that every version keeps the "both" estimate at or above the primary 1.36. Sensitivity B, which handles death separately, agrees with the primary analysis.

## Task 6: Boston

**Product term model** (site in the model). Ratio of aRRs, Boston vs the other 11 sites:

| Pattern | Ratio of aRRs | Boston aRR | Other 11 sites aRR |
|---|---|---|---|
| MVM only | 0.81 (0.54, 1.21) | 0.95 (0.69, 1.29) | 1.17 (0.91, 1.52) |
| AI only | 0.96 (0.63, 1.46) | 1.03 (0.76, 1.40) | 1.07 (0.80, 1.44) |
| Both | 1.48 (0.87, 2.51) | 1.66 (1.17, 2.35) | 1.12 (0.75, 1.66) |

- Boston contributes 37 of the "both" cases.
- The confidence interval for the ratio is wide and includes 1.

**Leave one site out.**
- Dropping any single site other than Boston leaves "both" between 1.31 (1.00, 1.73) and 1.48 (1.13, 1.94).
- Dropping Boston gives 1.11 (0.75, 1.65). Boston drives much of the joint association.
- MVM only ranges from 1.05 to 1.17 and AI only from 1.03 to 1.08 across all twelve leave-one-out fits.

## Task 7

The placental record table covers all 59,391 offspring: 47,090 with a placental record and 12,301 without. The largest differences are by site (SMD 0.73) and year (0.67). IH was 1.7% among offspring without a record and 1.0% among those with one. The risk ratio for IH, no record vs record, is 0.61 (0.48, 0.77) crude and 0.85 (0.66, 1.09) adjusted for site.

## Manuscript edits that follow

1. Table 1: drop the BMI, diabetes and chronic hypertension rows and update the preterm birth and SGA percentages (`task3_table1.csv`).
2. Methods: add one sentence on gestational age cleaning, and say that gestational age is not in the imputation, weights or outcome models.
3. Supplement: add Sensitivity A, A2, B, C and D, the Boston product term, and the leave-one-site-out results.
4. Make the placental record table the new eTable 1 and renumber the others.
