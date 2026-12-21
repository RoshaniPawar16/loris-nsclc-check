"""
Does the LORIS lung cancer score hold up on patients it was not trained on?

Run:  python check.py LORIS/02.Input/AllData.xlsx
Prints every number in the README and saves figure.png. Takes about a minute.
"""
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

rng = np.random.default_rng(1)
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


def find_matches(a, b, genome_b=None):
    """True where a record in a and a record in b agree on four values."""
    genome_b = b.FCNA.values if genome_b is None else genome_b
    def gap(x, y):
        return np.abs(x.values[:, None] - np.asarray(y)[None])
    return ((gap(a.FCNA, genome_b) <= 0.0002) & (a.FCNA.values[:, None] > 0.001)  # share of genome altered
            & (gap(a.TMB, b.TMB) <= 0.051)
            & (gap(a.Albumin, b.Albumin) <= 0.101)
            & (gap(a.Sex, b.Sex) == 0))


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
for name, d in [("with", training), ("without", training[~match.any(axis=1)])]:
    print(f"  AUC on Vanguri, trained {name} shared records: "
          f"{roc_auc_score(v_all.Response, train(ready(d), FEATURES)(v_all)):.3f} (n = {len(ready(d))})")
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
