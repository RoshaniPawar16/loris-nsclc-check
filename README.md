# Does the LORIS lung cancer score hold up on new patients?

LORIS is a published score that predicts who will respond to immunotherapy. It uses five inputs for lung cancer: TMB (number of tumour mutations), PD-L1, prior therapy, albumin and NLR (a blood cell ratio). The paper describes six inputs. The sixth, age, has no weight in the published lung cancer formula. I chose LORIS because it is simple, explainable, and the authors shared their code and data.

Paper: [Chang et al., *Nature Cancer* 2024](https://doi.org/10.1038/s43018-024-00772-7). Code and data: [rootchang/LORIS](https://github.com/rootchang/LORIS).

## Step 1: Are the test patients really new?

A test only counts if the model has not seen the patients before, so I checked this first. Patient IDs are renumbered in the shared file, so I compared values instead: share of the genome altered, TMB, albumin and sex. I chose these because both files record them, and share of the genome altered is given to four decimal places, so two different patients rarely have the same value. Two records match if sex is the same, TMB is within 0.05, albumin within 0.1 and share of genome altered within 0.0002. Records with almost no genome alteration can't be matched this way, so the count is a minimum.

**89 of the 246 records in the Vanguri test set match a training record.** Chance would give about 1. Survival time, which I did not use for matching, agrees within half a month in 55 of the 56 pairs that have it.

Does this change the result? Barely. Training without the shared records moves the AUC on Vanguri from 0.765 to 0.761. (AUC is the chance that the score ranks a responder above a non-responder: 0.5 is guessing, 1 is perfect.) LORIS does score higher on the shared records (0.85) than on the rest (0.70), but the two-input model shows the same gap (0.86 and 0.72). Since retraining changed so little, this looks more like a difference between the patients than memorising. I still left those records out of the next steps.

The paper's text says the training and Vanguri patients were treated at the same hospital (MSK), so shared patients are plausible. The paper describes its test data as unseen. I found no mention of shared patients in the paper, its reporting summary or its supplementary tables.

## Step 2: Does it beat a simpler model?

TMB and PD-L1 are already used in clinics. If five inputs are worth collecting, they should do better than those two.

![AUC of LORIS and of TMB + PD-L1 in four test sets](figure.png)

| Test set | Patients (responders) | LORIS | TMB + PD-L1 | Difference (95% interval) |
|---|---|---|---|---|
| Shim | 144 (45) | 0.692 | 0.725 | -0.032 (-0.066 to -0.001) |
| Ravi | 193 (75) | 0.755 | 0.743 | +0.012 (-0.015 to +0.039) |
| MSK1 | 74 (14) | 0.658 | 0.634 | +0.024 (-0.045 to +0.104) |
| Vanguri, not in training | 121 (34) | 0.705 | 0.720 | -0.015 (-0.066 to +0.035) |

**I found no clear gain from the three extra inputs.** In Shim, LORIS was borderline worse. Overall this agrees with the authors' own comparison (Extended Data Fig. 6d), where no difference was significant. They also report that the two-input model was worse at separating patients by survival, which I did not test.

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
- That the matching records are definitely the same people. The data are anonymised.
- That the test sets are fully separate. Vanguri and MSK1 also share at least 32 records, and Shim and Ravi lack the values needed to check.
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

This prints every number above and saves the same text to `results.txt`. As a check, the published formula gives an AUC of 0.768 on all of Vanguri, and the paper reports 0.77.

## Licence

Copyright (C) 2026 Roshani Pawar. This code is released under the GNU General Public License, version 3 (see `LICENSE`). LORIS, whose training procedure `check.py` repeats, is under the same licence.

I used an AI assistant (Claude) to help write the code and this page.
