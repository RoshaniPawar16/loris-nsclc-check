# Does the LORIS lung cancer score hold up on new patients?

LORIS is a published score that predicts who will respond to immunotherapy. It uses five inputs for lung cancer: TMB (number of tumour mutations), PD-L1, prior therapy, albumin and NLR (a blood cell ratio). The paper describes six inputs. The sixth, age, has no weight in the published lung cancer formula. I chose LORIS because it is simple, explainable, and the authors shared their code and data.

Paper: [Chang et al., *Nature Cancer* 2024](https://doi.org/10.1038/s43018-024-00772-7). Code and data: [rootchang/LORIS](https://github.com/rootchang/LORIS).

## Step 1: Are the test patients really new?

A test only counts if the model has not seen the patients before, so I checked this first. Patient IDs are renumbered in the shared file, so I compared values instead: share of the genome altered, TMB, albumin and sex. I chose these because both files record them. Share of the genome altered is given to four decimal places, but it does not identify a record on its own: 88 of 493 training records share their value with another training record. So the rule needs all four values. Two records match if sex is the same, TMB is within 0.05, albumin within 0.1 and share of genome altered within 0.0002. Training records with a share at or below 0.001 are left out of this rule, because many records have a share of zero.

**89 of the 246 records in the Vanguri test set match a training record.** Shuffling the share of genome altered gave 1.1 matches on average. Survival time, which I did not use for matching, agrees within half a month in 55 of the 56 pairs that have it.

A second rule covers the training records left out above: the four values agree and the ages are within one year. It matches 9 more Vanguri records. Shuffling TMB gave 0.3 such pairs on average. Together the two rules match 98 of the 246 records.

Does this change the result? Hardly. I repeated the authors' training procedure (10,000 random splits, averaged), and on all training records it gave the published weights to four decimal places. The AUC on Vanguri was 0.767 trained on all records and 0.764 without the 89 matching records. The change was 0.003 (95% interval -0.009 to 0.016). Without all 98 it was 0.763. (AUC is the chance that the score ranks a responder above a non-responder: 0.5 is guessing, 1 is perfect.)

A model trained on fewer records can change for that reason alone, so I also removed the same number of records at random. The random change was at least as large as the observed change in 97 of 200 tries.

I then scored three groups of Vanguri records with the published formula. On the 87 complete records that match neither the training data nor MSK1, the AUC was 0.778 (0.665 to 0.881). On the 87 that match training by either rule it was 0.837 (0.735 to 0.925). On the 27 that match MSK1 it was 0.632 (0.398 to 0.845). Models refitted without the matching records gave the same pattern. I do not know the cause of these differences. The MSK1 group has 8 responders, and I looked at the groups after seeing the data. I left the matching records out of the next steps.

The paper's text says the training and Vanguri patients were treated at the same hospital (MSK), so the two cohorts can have patients in common. The paper describes its test data as unseen. I found no mention of matching records in the paper or its supplementary tables.

## Step 2: Does it beat a simpler model?

TMB and PD-L1 are already used in clinics. If five inputs are worth collecting, they should do better than those two.

![AUC of LORIS and of TMB + PD-L1 in four test sets](figure.png)

| Test set | Patients (responders) | LORIS | TMB + PD-L1 | Difference (95% interval) |
|---|---|---|---|---|
| Shim | 144 (45) | 0.692 | 0.725 | -0.032 (-0.066 to -0.001) |
| Ravi | 193 (75) | 0.755 | 0.743 | +0.012 (-0.015 to +0.039) |
| MSK1 | 74 (14) | 0.658 | 0.634 | +0.024 (-0.045 to +0.104) |
| Vanguri, not in training | 121 (34) | 0.705 | 0.720 | -0.015 (-0.066 to +0.035) |

**I found no clear gain from the three extra inputs.** The 95% intervals for the difference are -0.066 to -0.001 in Shim, -0.015 to +0.039 in Ravi, -0.045 to +0.104 in MSK1 and -0.066 to +0.035 in Vanguri. On Shim the interval excludes zero, with the two-input model higher. I made four comparisons and applied no correction for that. On the Vanguri records, this agrees with the authors' own comparison (Extended Data Fig. 6d). They also report that the two-input model was worse at separating patients by survival, which I did not test.

## Step 3: So what is the score using?

I shuffled one input at a time and measured how much AUC was lost. Shuffling breaks the link between that input and the patient, so if the score gets no worse, it was not relying on it. A bigger loss means the score relies on that input more.

| Test set | TMB | PD-L1 | Prior therapy | Albumin | NLR |
|---|---|---|---|---|---|
| Shim | 0.08 | 0.12 | 0.00 | -0.02 | 0.00 |
| Ravi | 0.11 | 0.10 | 0.03 | n/a | n/a |
| MSK1 | 0.04 | 0.07 | 0.03 | 0.00 | 0.00 |
| Vanguri, not in training | 0.06 | 0.16 | 0.01 | 0.00 | 0.00 |

n/a: albumin and NLR were not available for Ravi, so the authors filled in one average value for everyone.

**Mostly PD-L1 and TMB**, which fits Step 2.

## What this does not show

- That LORIS is wrong. The test sets are small, so a modest gain could be missed.
- That a matching pair of records describes one person. The data are anonymised.
- That the test sets are fully separate. 32 Vanguri records also match an MSK1 record, and Shim and Ravi lack the values needed to check.
- Anything about patients without a PD-L1 result. They are left out, as in the original model.
- Whether the extra inputs help predict survival. I only looked at response.

## What I would do next

Add tumour gene expression and ask the same question: does it improve on TMB and PD-L1, in patients the model has never seen?

## Run it

```bash
pip install -r requirements.txt
python check.py LORIS/02.Input/AllData.xlsx
```

If the data file is not there, the script downloads LORIS at commit c608549 into the `LORIS` folder. It stops if that folder is at any other commit. The package versions in `requirements.txt` are exact.

This prints every number above and saves the same text to `results.txt`. It takes about four minutes. One slow step (random removal with the authors' procedure) runs with `python check.py LORIS/02.Input/AllData.xlsx --authors-random` and saves its lines to `random_removal_authors.txt`. As a check, the published formula gives an AUC of 0.768 on all of Vanguri, and the paper reports 0.77.

## Licence

Copyright (C) 2026 Roshani Pawar. This code is released under the GNU General Public License, version 3 (see `LICENSE`). LORIS, whose training procedure `check.py` repeats, is under the same licence.

I used an AI assistant (Claude) to help write the code and this page.
