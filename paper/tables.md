# Tables

Made by figures.py from results.txt. Do not edit by hand.

## Table 1. Vanguri records matching a training record, and the control cohorts

Chance is the count after shuffling one value among the Vanguri records, 1,000 times.

| Rule | Vanguri records matching (of 246) | Value shuffled | Chance, average | Chance, most |
|---|---|---|---|---|
| Main rule: sex the same, TMB within 0.05, albumin within 0.1, share of genome altered within 0.0002 | 89 | Share of genome altered | 1.1 | 5 |
| Second rule, for training records at or below the 0.001 floor: the four values agree and ages are within 1 year | 9 more | TMB | 0.3 | 3 |

Control cohorts: the main rule between Vanguri and records that are not lung cancer.

| Control | Records compared | Vanguri records with a match | Control records matched |
|---|---|---|---|
| Chowell, other cancer types | 941 | 2 of 246 | 2 of 941 |
| MSK1, other cancer types | 325 | 1 of 246 | 1 of 325 |
| MSK2 | 104 | 2 of 246 | 2 of 104 |

Pooled over the three controls there are 5 matching pairs in 1,370 control records. The same rate applied to the 538 training records gives 2.0 pairs.

Within one cohort: the main rule applied to every pair of records inside the same cohort.

| Cohort | Records | Matching pairs | Records in a matching pair |
|---|---|---|---|
| Training | 538 | 1 | 2 |
| Vanguri | 246 | 0 | 0 |
| MSK1 | 128 | 0 | 0 |

## Table 2. Agreement of matched pairs on values not used for matching

| Value | Rule | Vanguri and training pairs | Vanguri and MSK1 pairs |
|---|---|---|---|
| Age | within 1 year | 88 of 89 | 16 of 32 |
| Survival time | within half a month, pairs with both recorded | 55 of 56 | 23 of 25 |
| Drug class | same drug class | 89 of 89 | 32 of 32 |
| Response | same | 84 of 89 | 30 of 32 |
| Prior therapy | same | 78 of 89 | 28 of 32 |
| PD-L1 | same value, pairs with both recorded | 51 of 73 | 18 of 25 |
| NLR | within 0.05 | 3 of 89 | 0 of 32 |
| Age, 2 whole years or less | | 88 of 89 | 31 of 32 |
| PD-L1 within 10 points | | 65 of 73 | 24 of 25 |
| PD-L1 rank correlation (Spearman) | | 0.93 in 73 pairs | 0.82 in 25 pairs |
| NLR rank correlation (Spearman) | | 0.84 in 89 pairs | 0.74 in 32 pairs |

Age difference in whole years, Vanguri and training pairs: 0 years: 44, 1 years: 44, 10 years: 1.

Age difference in whole years, Vanguri and MSK1 pairs: 0 years: 8, 1 years: 8, 2 years: 15, 11 years: 1.

## Table 3. Vanguri records that match a training record by the main rule and those that do not

Median with quartiles in brackets. Rows given as number codes are in Table S2.

| Characteristic | Matching training | Not matching training |
|---|---|---|
| Records | 89 | 157 |
| Responders | 22 of 89 | 39 of 157 |
| Age in years | 66.0 (62.0 to 72.0) | 68.0 (61.0 to 75.0) |
| Female | 45 of 89 | 89 of 157 |
| PD-L1 recorded | 80 of 89 | 121 of 157 |
| PD-L1 percent, where recorded | 5.0 (0.0 to 60.0) | 5.0 (0.0 to 70.0) |
| TMB | 7.0 (3.9 to 11.8) | 7.9 (4.4 to 12.3) |
| Prior therapy | 60 of 89 | 108 of 157 |
| Sequencing panel IMPACT341 | 0 of 89 | 6 of 157 |
| Sequencing panel IMPACT410 | 21 of 89 | 32 of 157 |
| Sequencing panel IMPACT468 | 68 of 89 | 119 of 157 |
| Albumin | 3.7 (3.4 to 4.1) | 3.8 (3.4 to 4.1) |
| NLR | 4.8 (3.4 to 7.0) | 5.0 (3.6 to 7.6) |
| Share of genome altered | 0.1299 (0.0514 to 0.3165) | 0.1261 (0.0123 to 0.3254) |

Note: the data file codes sex as 0 or 1 and does not say which is which. I inferred that code 0 is female. Table 1 of the LORIS paper gives 134 female and 112 male participants for Vanguri. The file has 134 records with code 0 and 112 with code 1.

Note: the main rule cannot match a share of genome altered at or below 0.001. So the matching group is selected on that value by the rule.

No statistical test was run on any characteristic.

# Supplementary tables

## Table S1. Vanguri records matching a training record under other rules

Sex must be the same under every rule. Chance is the count after shuffling the share of genome altered among the Vanguri records, 1,000 times.

| Rule | Share of genome altered within | TMB within | Albumin within | Matches (of 246) | Chance, average | Chance, most |
|---|---|---|---|---|---|---|
| Main rule | 0.0002 | 0.05 | 0.1 | 89 | 1.1 | 5 |
| Identical values | 0 | 0 | 0 | 88 | 0.4 | 4 |
| Tolerances halved | 0.0001 | 0.025 | 0.05 | 88 | 0.6 | 4 |
| Tolerances doubled | 0.0004 | 0.1 | 0.2 | 92 | 3.0 | 9 |
| Tolerances five times wider | 0.001 | 0.25 | 0.5 | 96 | 12.0 | 26 |
| Main rule without albumin | 0.0002 | 0.05 | not used | 91 | 3.8 | 10 |
| Main rule without TMB | 0.0002 | not used | 0.1 | 98 | 23.0 | 39 |

With a rounding allowance of 1e-9 on the genome tolerance, the main rule gives 89 and the main rule without TMB gives 102.

Note: under "Identical values", two values count as identical if they differ by less than 1e-9.

## Table S2. Characteristics given as number codes, for the two groups of Table 3

| Characteristic | Matching training | Not matching training |
|---|---|---|
| Drug code 0 | 83 of 89 | 151 of 157 |
| Drug code 1 | 6 of 89 | 6 of 157 |
| Histology code 1 | 65 of 89 | 120 of 157 |
| Histology code 2 | 15 of 89 | 21 of 157 |
| Histology code 3 | 9 of 89 | 16 of 157 |
| Smoking status code 0 | 6 of 89 | 22 of 157 |
| Smoking status code 1 | 83 of 89 | 135 of 157 |
| Performance status code 0 | 13 of 89 | 15 of 157 |
| Performance status code 1 | 67 of 89 | 126 of 157 |
| Performance status code 2 | 9 of 89 | 15 of 157 |
| Performance status code 3 | 0 of 89 | 1 of 157 |

Note: the data file gives drug, histology, smoking status and performance status as number codes without a key. They are shown as codes.

Note: drug code 0 is taken as PD-1/PD-L1. Table 1 of the LORIS paper gives 234 such participants for Vanguri. The file has 234 records with code 0 and 12 with code 1.

## Table S3. AUC on three groups of Vanguri records, with training matches counted by either rule

| Model | Group | Records | Responders | AUC | 95% interval |
|---|---|---|---|---|---|
| Published formula | matching neither | 87 | 25 | 0.778 | 0.665 to 0.881 |
| Published formula | matching training by either rule | 87 | 20 | 0.837 | 0.735 to 0.925 |
| Published formula | matching MSK1 | 27 | 8 | 0.632 | 0.398 to 0.845 |
| Five inputs, refitted without the records of both rules | matching neither | 87 | 25 | 0.781 | 0.664 to 0.887 |
| Five inputs, refitted without the records of both rules | matching training by either rule | 87 | 20 | 0.821 | 0.715 to 0.911 |
| Five inputs, refitted without the records of both rules | matching MSK1 | 27 | 8 | 0.632 | 0.392 to 0.850 |
| TMB + PD-L1, refitted without the records of both rules | matching neither | 87 | 25 | 0.770 | 0.655 to 0.871 |
| TMB + PD-L1, refitted without the records of both rules | matching training by either rule | 87 | 20 | 0.844 | 0.750 to 0.922 |
| TMB + PD-L1, refitted without the records of both rules | matching MSK1 | 27 | 8 | 0.625 | 0.401 to 0.830 |

## Table S4. The same three groups with training matches counted by the main rule only

The two refitted models here were fitted without the 89 records of the main rule.

| Model | Group | Records | Responders | AUC | 95% interval |
|---|---|---|---|---|---|
| Published formula | matching neither | 94 | 26 | 0.763 | 0.650 to 0.865 |
| Published formula | matching training | 80 | 19 | 0.854 | 0.753 to 0.935 |
| Published formula | matching MSK1 | 27 | 8 | 0.632 | 0.407 to 0.848 |
| Five inputs, refitted without matching records | matching neither | 94 | 26 | 0.762 | 0.650 to 0.866 |
| Five inputs, refitted without matching records | matching training | 80 | 19 | 0.850 | 0.748 to 0.933 |
| Five inputs, refitted without matching records | matching MSK1 | 27 | 8 | 0.605 | 0.375 to 0.826 |
| TMB + PD-L1, refitted without matching records | matching neither | 94 | 26 | 0.753 | 0.644 to 0.850 |
| TMB + PD-L1, refitted without matching records | matching training | 80 | 19 | 0.860 | 0.768 to 0.936 |
| TMB + PD-L1, refitted without matching records | matching MSK1 | 27 | 8 | 0.632 | 0.414 to 0.836 |

Note: the MSK1 group holds the same records in Tables S3 and S4. Its interval for the published formula differs a little because the resamples differ.
