# Tables

Made by figures.py from results.txt. Do not edit by hand.

## Table 1. Vanguri records matching a training record, by matching rule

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

Control cohorts: the main rule between Vanguri and records that are not lung cancer.

| Control | Records compared | Vanguri records with a match | Control records matched |
|---|---|---|---|
| Chowell, other cancer types | 941 | 2 of 246 | 2 of 941 |
| MSK1, other cancer types | 325 | 1 of 246 | 1 of 325 |
| MSK2 | 104 | 2 of 246 | 2 of 104 |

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

## Table 3. Vanguri records that match a training record and those that do not

Median with quartiles in brackets.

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

Note: the data file codes sex as 0 or 1 and does not say which is which. I inferred that code 0 is female. Table 1 of the LORIS paper gives 134 female and 112 male participants for Vanguri. The file has 134 records with code 0 and 112 with code 1.
