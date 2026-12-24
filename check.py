"""
Does the LORIS lung cancer score hold up on patients it was not trained on?

Run:  python check.py LORIS/02.Input/AllData.xlsx
Prints every number in the README and the paper, saves the same text to results.txt,
and saves figure.png. Takes a few minutes.
"""
import builtins
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

rng = np.random.default_rng(1)
rng_paper = np.random.default_rng(2)  # separate random numbers for Steps 4 to 9, so Steps 1 to 3 print what they always did
results_file = open("results.txt", "w")


def print(*args):
    """Print to the screen and save the same line to results.txt."""
    builtins.print(*args)
    builtins.print(*args, file=results_file, flush=True)

FEATURES = ["TMB", "PDL1_TPS(%)", "Systemic_therapy_history", "Albumin", "NLR"]
WEIGHTS = np.array([0.0353, 0.0111, -0.375, 0.2924, -0.0103])  # published formula, from the LORIS README


def load(*sheets):
    """Lung cancer patients from one or more sheets of the LORIS data file."""
    d = pd.concat([pd.read_excel(sys.argv[1], sheet_name=s) for s in sheets], ignore_index=True)
    return d[d.CancerType == "NSCLC"].reset_index(drop=True)


def ready(d):
    """Keep patients with every input recorded, and cap TMB and NLR as the LORIS code does."""
    d = d.dropna(subset=FEATURES + ["Response"]).copy()
    d["TMB"], d["NLR"] = d.TMB.clip(upper=50), d.NLR.clip(upper=25)
    return d


def loris(d):
    """The published score. The constant term is left out because it does not change the ranking."""
    return d[FEATURES].values @ WEIGHTS


def train(d, columns):
    """Fit a model using the settings in the LORIS code."""
    model = make_pipeline(StandardScaler(), LogisticRegression(
        solver="saga", l1_ratio=1, C=0.1, class_weight="balanced", max_iter=20000, random_state=1))
    model.fit(d[columns].values, d.Response)
    return lambda new: model.decision_function(new[columns].values)


def find_matches(a, b, genome_b=None, genome=0.0002, tmb=0.051, albumin=0.101):
    """True where a record in a and a record in b agree on four values. albumin=None leaves albumin out."""
    genome_b = b.FCNA.values if genome_b is None else genome_b
    def gap(x, y):
        return np.abs(x.values[:, None] - np.asarray(y)[None])
    found = ((gap(a.FCNA, genome_b) <= genome) & (a.FCNA.values[:, None] > 0.001)  # share of genome altered
             & (gap(a.TMB, b.TMB) <= tmb)
             & (gap(a.Sex, b.Sex) == 0))
    return found if albumin is None else found & (gap(a.Albumin, b.Albumin) <= albumin)


def resample(y, scores, n=2000):
    """AUC of each score in n resamples of the records (drawn with replacement). One row per resample."""
    y, draws = np.asarray(y), []
    while len(draws) < n:
        i = rng_paper.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(y):
            draws.append([roc_auc_score(y[i], s[i]) for s in scores])
    return np.array(draws)


def agreement(title, v, other):
    """Print how many matched pairs agree on the values that were not used to find them."""
    def line(field, rule, agree, have=None):
        have = pd.Series(True, index=v.index) if have is None else have
        print(f"  {title} | {field} | {rule} | agree {int((agree & have).sum())} of {int(have.sum())}"
              f" | disagree {int((~agree & have).sum())}")
        return ~agree & have
    pdl1 = "PDL1_TPS(%)"
    line("age", "within 1 year", (v.Age - other.Age).abs() <= 1)
    line("survival", "within half a month, pairs with both recorded",
         (v.OS_Months - other.OS_Months).abs() < 0.5, v.OS_Months.notna() & other.OS_Months.notna())
    line("drug", "same drug class", v.Drug == other.Drug)
    differ = line("response", "same", v.Response == other.Response)
    print(f"    of these, Vanguri responder and other record non-responder: {int((differ & (v.Response == 1)).sum())},"
          f" the reverse: {int((differ & (v.Response == 0)).sum())}")
    differ = line("prior therapy", "same", v.Systemic_therapy_history == other.Systemic_therapy_history)
    print(f"    of these, Vanguri no prior therapy and other record prior therapy: "
          f"{int((differ & (v.Systemic_therapy_history == 0)).sum())},"
          f" the reverse: {int((differ & (v.Systemic_therapy_history == 1)).sum())}")
    line("PD-L1", "same value, pairs with both recorded", v[pdl1] == other[pdl1], v[pdl1].notna() & other[pdl1].notna())
    print(f"    PD-L1 recorded in Vanguri only: {int((v[pdl1].notna() & other[pdl1].isna()).sum())},"
          f" in the other record only: {int((v[pdl1].isna() & other[pdl1].notna()).sum())},"
          f" in neither: {int((v[pdl1].isna() & other[pdl1].isna()).sum())}")
    line("NLR", "within 0.05", (v.NLR - other.NLR).abs() <= 0.05)


training = load("Chowell_train", "Chowell_test")
shim, ravi, msk1, vanguri = [load(s) for s in ("Shim_NSCLC", "Ravi_NSCLC", "MSK1", "Vanguri_NSCLC")]

# ---- Step 1. Are any test patients also in the training data? ----
match = find_matches(training, vanguri)
in_training = match.any(axis=0)
chance = [find_matches(training, vanguri, rng.permutation(vanguri.FCNA.values)).any(axis=0).sum() for _ in range(1000)]
print(f"Step 1. Vanguri records matching training: {in_training.sum()} of {len(vanguri)}")
print(f"  expected by chance: {np.mean(chance):.1f} on average, {max(chance)} at most in 1,000 tries")

# Check the matches on two values that were not used to find them
v = vanguri[in_training].reset_index(drop=True)
t = training.iloc[match[:, in_training].argmax(axis=0)].reset_index(drop=True)
both = v.OS_Months.notna() & t.OS_Months.notna()
print(f"  age within a year: {((v.Age - t.Age).abs() <= 1).sum()} of {len(v)}")
print(f"  survival within half a month: {((v.OS_Months - t.OS_Months).abs()[both] < 0.5).sum()} of {both.sum()}")
print(f"  MSK1 matching training: {find_matches(training, msk1).any(axis=0).sum()}, "
      f"Vanguri matching MSK1: {find_matches(msk1, vanguri).any(axis=0).sum()}")

# Does the overlap inflate the result? Train with and without the shared records.
v_all = ready(vanguri)
retrained = {}  # scores on Vanguri from each of the two fits, kept for Step 5
for name, d in [("with", training), ("without", training[~match.any(axis=1)])]:
    retrained[name] = train(ready(d), FEATURES)(v_all)
    print(f"  AUC on Vanguri, trained {name} shared records: "
          f"{roc_auc_score(v_all.Response, retrained[name]):.3f} (n = {len(ready(d))})")
print(f"  AUC on Vanguri, published formula: {roc_auc_score(v_all.Response, loris(v_all)):.3f} (paper: 0.77)")

# ---- Step 2. Does LORIS beat TMB and PD-L1 on their own? ----
two_markers = train(ready(training), ["TMB", "PDL1_TPS(%)"])
for name, d in [("in training", vanguri[in_training]), ("not in training", vanguri[~in_training])]:
    d = ready(d)
    print(f"Vanguri, {name}: LORIS {roc_auc_score(d.Response, loris(d)):.2f}, "
          f"TMB + PD-L1 {roc_auc_score(d.Response, two_markers(d)):.2f} (n = {len(d)})")
cohorts = {"Shim": shim, "Ravi": ravi, "MSK1": msk1, "Vanguri, not in training": vanguri[~in_training]}
print("Step 2. AUC with 95% interval")
rows = []
for name, d in cohorts.items():
    d = ready(d)
    y, scores = d.Response.values, [loris(d), two_markers(d)]
    draws = []
    while len(draws) < 2000:  # resample patients to see how much the AUC could vary
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(y):
            draws.append([roc_auc_score(y[i], s[i]) for s in scores])
    draws = np.array(draws)
    auc = [roc_auc_score(y, s) for s in scores]
    low, high = np.percentile(draws, [2.5, 97.5], axis=0)
    dlow, dhigh = np.percentile(draws[:, 0] - draws[:, 1], [2.5, 97.5])
    rows.append((f"{name} (n={len(y)})", auc, low, high))
    print(f"  {name} | {len(y)} ({y.sum()}) | {auc[0]:.2f} | {auc[1]:.2f} | "
          f"{auc[0] - auc[1]:+.2f} ({dlow:+.2f} to {dhigh:+.2f})")

# ---- Step 3. Which inputs carry the score? ----
print("Step 3. AUC lost when one input is shuffled (average of 200 shuffles)")
for name, d in cohorts.items():
    d = ready(d)
    base, lost = roc_auc_score(d.Response, loris(d)), {}
    for f in FEATURES:
        if d[f].nunique() == 1:
            lost[f] = "not measured"
            continue
        drops = [base - roc_auc_score(d.Response, loris(d.assign(**{f: rng.permutation(d[f].values)}))) for _ in range(200)]
        lost[f] = f"{np.mean(drops):.2f}"
    print(f"  {name} | " + " | ".join(lost.values()))

# ---- Figure ----
fig, ax = plt.subplots(figsize=(6.2, 2.9))
for k, (label, auc, low, high) in enumerate(rows):
    for j, (color, marker, legend) in enumerate([("#0B5FA5", "o", "LORIS (5 inputs)"), ("#6B6B6B", "s", "TMB + PD-L1 only")]):
        y = k + (j - 0.5) * 0.28
        ax.plot([low[j], high[j]], [y, y], color=color)
        ax.plot(auc[j], y, marker, color=color, label=legend if k == 0 else None)
ax.axvline(0.5, color="#999999", ls=":", lw=1)
ax.set_yticks(range(len(rows)), [r[0] for r in rows])
ax.set_ylim(len(rows) - 0.5, -0.5)
ax.set_xlabel("AUC for response, with 95% interval (0.5 = guessing)")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.45, 1.0))
fig.savefig("figure.png", dpi=200, bbox_inches="tight")

# =====================================================================================
# Steps 4 to 9 print the remaining numbers used in the paper. They use their own random
# numbers (rng_paper), so everything printed above is unchanged.
# =====================================================================================

# ---- Step 4. Cohort sizes ----
print("Step 4. Lung cancer records in each cohort")
print(f"  training (Chowell_train + Chowell_test): {len(training)}, with every input recorded: {len(ready(training))}")
for name, d in [("Vanguri", vanguri), ("MSK1", msk1), ("Shim", shim), ("Ravi", ravi)]:
    print(f"  {name}: {len(d)}, with every input recorded: {len(ready(d))}")
print(f"  training records matched by a Vanguri record: {match.any(axis=1).sum()}")
print(f"  Vanguri records with more than one matching training record: {(match.sum(axis=0) > 1).sum()}, "
      f"training records with more than one matching Vanguri record: {(match.sum(axis=1) > 1).sum()}")
print(f"  share of genome altered at or below 0.001, so not matchable: Vanguri {(vanguri.FCNA <= 0.001).sum()}, "
      f"training {(training.FCNA <= 0.001).sum()}, MSK1 {(msk1.FCNA <= 0.001).sum()}")

# ---- Step 5. Does the count depend on the tolerances? ----
# The other rules scale the three tolerances of the main rule (0.0002, 0.05, 0.1). A tiny amount (1e-9) is
# added so that two values exactly one tolerance apart are not lost to rounding in the computer's arithmetic.
print("Step 5. Vanguri records matching training under other tolerances (chance: 1,000 shuffles of share of genome altered)")
print("  rule | genome altered within | TMB within | albumin within | matches | chance average | chance most")
print(f"  main rule | 0.0002 | 0.05 | 0.1 | {in_training.sum()} | {np.mean(chance):.1f} | {max(chance)}")
tiny = 1e-9
rules = [("identical", dict(genome=tiny, tmb=tiny, albumin=tiny), "0 | 0 | 0"),
         ("half", dict(genome=0.0001 + tiny, tmb=0.025 + tiny, albumin=0.05 + tiny), "0.0001 | 0.025 | 0.05"),
         ("doubled", dict(genome=0.0004 + tiny, tmb=0.1 + tiny, albumin=0.2 + tiny), "0.0004 | 0.1 | 0.2"),
         ("five times wider", dict(genome=0.001 + tiny, tmb=0.25 + tiny, albumin=0.5 + tiny), "0.001 | 0.25 | 0.5"),
         ("main rule without albumin", dict(albumin=None), "0.0002 | 0.05 | not used")]
for name, tolerances, shown in rules:
    found = find_matches(training, vanguri, **tolerances).any(axis=0).sum()
    by_chance = [find_matches(training, vanguri, rng_paper.permutation(vanguri.FCNA.values), **tolerances).any(axis=0).sum()
                 for _ in range(1000)]
    print(f"  {name} | {shown} | {found} | {np.mean(by_chance):.1f} | {max(by_chance)}")

# ---- Step 6. How sure is the AUC change from retraining? ----
# The two fits are fixed. The Vanguri records are resampled 2,000 times, so the interval reflects
# the size of the test set only, not what a different training set would give.
y_all = v_all.Response.values
draws = resample(y_all, [retrained["with"], retrained["without"]])
auc_with, auc_without = [roc_auc_score(y_all, retrained[k]) for k in ("with", "without")]
low, high = np.percentile(draws[:, 0] - draws[:, 1], [2.5, 97.5])
print("Step 6. AUC change on Vanguri when the matching records are left out of training (2,000 resamples of the test records)")
print(f"  records: {len(y_all)}, responders: {y_all.sum()}")
print(f"  AUC trained with matching records: {auc_with:.3f}, without: {auc_without:.3f}")
print(f"  change (with minus without): {auc_with - auc_without:.3f} (95% interval {low:.3f} to {high:.3f})")

# ---- Step 7. AUC on matching records and on the rest ----
print("Step 7. AUC on Vanguri records that match training and on the rest (2,000 resamples each)")
groups = {}
for name, d in [("matching", vanguri[in_training]), ("rest", vanguri[~in_training])]:
    d = ready(d)
    scores = [loris(d), two_markers(d)]
    groups[name] = (d.Response.values, scores, resample(d.Response.values, scores))
    print(f"  {name} records: {len(d)}, responders: {d.Response.sum()}")
for j, model in enumerate(["LORIS", "TMB + PD-L1"]):
    aucs = {}
    for name, (y, scores, draws) in groups.items():
        aucs[name] = roc_auc_score(y, scores[j])
        low, high = np.percentile(draws[:, j], [2.5, 97.5])
        print(f"  {model} | {name} | {aucs[name]:.2f} | {low:.2f} to {high:.2f}")
    low, high = np.percentile(groups["matching"][2][:, j] - groups["rest"][2][:, j], [2.5, 97.5])
    print(f"  {model} | gap (matching minus rest) | {aucs['matching'] - aucs['rest']:.2f} | {low:.2f} to {high:.2f}")

# ---- Step 8. How 246 Vanguri records become 121 ----
rest = vanguri[~in_training]
print("Step 8. Vanguri records used in the comparison with TMB + PD-L1")
print(f"  all Vanguri records: {len(vanguri)}")
print(f"  removed because they match a training record: {in_training.sum()}, leaving {len(rest)}")
print(f"  removed because PD-L1 is not recorded: {rest['PDL1_TPS(%)'].isna().sum()}, leaving {len(ready(rest))}")
print(f"  removed because any other input or the response is not recorded: "
      f"{rest[[f for f in FEATURES if f != 'PDL1_TPS(%)'] + ['Response']].isna().any(axis=1).sum()}")
print(f"  of the {in_training.sum()} matching records, PD-L1 is not recorded in "
      f"{vanguri[in_training]['PDL1_TPS(%)'].isna().sum()}, leaving {len(ready(vanguri[in_training]))}")

# ---- Step 9. Do matched pairs agree on values that were not used for matching? ----
print("Step 9. Agreement on values not used for matching")
print("  pairs | field | rule | agree | disagree")
agreement("Vanguri and training", v, t)
match_msk1 = find_matches(msk1, vanguri)
in_msk1 = match_msk1.any(axis=0)
print(f"  Vanguri records matching MSK1: {in_msk1.sum()} of {len(vanguri)}, MSK1 records matched: {match_msk1.any(axis=1).sum()} of {len(msk1)}")
print(f"  Vanguri records with more than one matching MSK1 record: {(match_msk1.sum(axis=0) > 1).sum()}")
agreement("Vanguri and MSK1", vanguri[in_msk1].reset_index(drop=True),
          msk1.iloc[match_msk1[:, in_msk1].argmax(axis=0)].reset_index(drop=True))
print(f"  Vanguri records matching training or MSK1: {(in_training | in_msk1).sum()} of {len(vanguri)}")
print(f"  Vanguri records matching both: {(in_training & in_msk1).sum()}")
print(f"  Vanguri records matching neither: {(~in_training & ~in_msk1).sum()}, "
      f"of which with every input recorded: {len(ready(vanguri[~in_training & ~in_msk1]))}")
results_file.close()
