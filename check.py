"""
Does the LORIS lung cancer score hold up on patients it was not trained on?

Run:  python check.py LORIS/02.Input/AllData.xlsx
Prints every number in the README and the paper, saves the same text to results.txt,
and saves figure.png. Takes a few minutes.

If the data file is not there, the script downloads the LORIS repository at the fixed
commit below. It stops if the LORIS folder is at any other commit, if a package version
differs from requirements.txt, or if the data file is not the expected one.

One step is too slow for the normal run (about 25 minutes on eight processors):
    python check.py LORIS/02.Input/AllData.xlsx --authors-random
runs it and saves its lines to random_removal_authors.txt. The normal run then prints
those saved lines as Step 36, so results.txt still holds every number.
"""
import builtins
import hashlib
import importlib.metadata
import inspect
import os
import platform
import subprocess
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import train_test_split
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

LORIS_URL = "https://github.com/rootchang/LORIS.git"
LORIS_COMMIT = "c608549fb81ef070e2d2c0f3f337db668d201a5a"
PATHS = [a for a in sys.argv[1:] if not a.startswith("--")]
DATA = PATHS[0] if PATHS else "LORIS/02.Input/AllData.xlsx"
SLOW = next((a for a in sys.argv[1:] if a.startswith("--authors-random")), None)  # see the note at the top
REPEATS = int(SLOW.split("=")[1]) if SLOW and "=" in SLOW else 200
SAVED = Path(__file__).parent / "random_removal_authors.txt"


def fetch_loris(data_file):
    """Download LORIS at the fixed commit if the data file is missing, then check the commit."""
    repo = Path(data_file).parent.parent
    if not Path(data_file).exists():
        subprocess.run(["git", "clone", LORIS_URL, str(repo)], check=True)
        subprocess.run(["git", "-C", str(repo), "checkout", LORIS_COMMIT], check=True)
    found = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    if found != LORIS_COMMIT:
        sys.exit(f"{repo} is not the LORIS repository at commit {LORIS_COMMIT}. Remove it and run again.")


DATA_SHA256 = "d7ad5c4aeb1033d9b36e520d63acfd8efdc5f6e3f5d52ae0f9abf0d6fe922218"


def check_setup(data_file):
    """Stop if an installed package differs from requirements.txt, or the data file is not the expected one."""
    wrong = []
    for line in (Path(__file__).parent / "requirements.txt").read_text().split():
        package, wanted = line.split("==")
        installed = importlib.metadata.version(package)
        if installed != wanted:
            wrong.append(f"{package} {installed} is installed, requirements.txt asks for {wanted}")
    if wrong:
        sys.exit("Package versions differ from requirements.txt, so the numbers may not reproduce:\n  "
                 + "\n  ".join(wrong) + "\nRun: pip install -r requirements.txt")
    found = hashlib.sha256(Path(data_file).read_bytes()).hexdigest()
    if found != DATA_SHA256:
        sys.exit(f"{data_file} is not the expected data file.\n  SHA-256 found:    {found}\n  SHA-256 expected: {DATA_SHA256}")


fetch_loris(DATA)
check_setup(DATA)
rng = np.random.default_rng(1)
rng_paper = np.random.default_rng(2)  # separate random numbers for Steps 4 to 9, so Steps 1 to 3 print what they always did
results_file = open(os.devnull if SLOW else "results.txt", "w")  # the slow run leaves results.txt alone


def print(*args):
    """Print to the screen and save the same line to results.txt."""
    builtins.print(*args)
    builtins.print(*args, file=results_file, flush=True)

FEATURES = ["TMB", "PDL1_TPS(%)", "Systemic_therapy_history", "Albumin", "NLR"]
WEIGHTS = np.array([0.0353, 0.0111, -0.375, 0.2924, -0.0103])  # published formula, from the LORIS README


def load(*sheets):
    """Lung cancer patients from one or more sheets of the LORIS data file."""
    d = pd.concat([pd.read_excel(DATA, sheet_name=s) for s in sheets], ignore_index=True)
    return d[d.CancerType == "NSCLC"].reset_index(drop=True)


def load_other(*sheets):
    """Patients with any cancer other than lung cancer, from one or more sheets."""
    d = pd.concat([pd.read_excel(DATA, sheet_name=s) for s in sheets], ignore_index=True)
    return d[d.CancerType != "NSCLC"].reset_index(drop=True)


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


def find_matches(a, b, genome_b=None, genome=0.0002, tmb=0.051, albumin=0.101, floor=0.001):
    """True where a record in a and a record in b agree on four values. albumin=None or tmb=None leaves that value out.
    Records in a with a share of genome altered at or below the floor are not matched. floor=None drops the floor."""
    genome_b = b.FCNA.values if genome_b is None else genome_b
    def gap(x, y):
        return np.abs(x.values[:, None] - np.asarray(y)[None])
    found = (gap(a.FCNA, genome_b) <= genome) & (gap(a.Sex, b.Sex) == 0)  # share of genome altered, and sex
    found = found if floor is None else found & (a.FCNA.values[:, None] > floor)
    found = found if tmb is None else found & (gap(a.TMB, b.TMB) <= tmb)
    return found if albumin is None else found & (gap(a.Albumin, b.Albumin) <= albumin)


def resample(y, scores, n=2000, random=None):
    """AUC of each score in n resamples of the records (drawn with replacement). One row per resample.
    Every score is computed on the same resampled records, so differences between scores are paired."""
    random = rng_paper if random is None else random
    y, draws = np.asarray(y), []
    while len(draws) < n:
        i = random.integers(0, len(y), len(y))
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


def closeness(title, v, other):
    """Print how far apart the two values of a matched pair are, for age, NLR and PD-L1."""
    pdl1 = "PDL1_TPS(%)"
    years = (v.Age - other.Age).abs().round().astype(int)  # difference rounded to the nearest whole year
    counts = years.value_counts().sort_index()
    print(f"  {title} | age difference in whole years (pairs at each): "
          + ", ".join(f"{y} years: {n}" for y, n in counts.items()))
    print(f"  {title} | age difference of 2 whole years or less: {int((years <= 2).sum())} of {len(v)}")
    print(f"  {title} | NLR rank correlation (Spearman): {v.NLR.corr(other.NLR, method='spearman'):.2f} in {len(v)} pairs")
    have = v[pdl1].notna() & other[pdl1].notna()
    print(f"  {title} | PD-L1 within 10 points: {int(((v[pdl1] - other[pdl1]).abs() <= 10)[have].sum())} of {int(have.sum())}")
    print(f"  {title} | PD-L1 rank correlation (Spearman): "
          f"{v[pdl1][have].corr(other[pdl1][have], method='spearman'):.2f} in {int(have.sum())} pairs")


def middle(x):
    """Median and quartiles of the recorded values, as text."""
    x = x.dropna()
    q1, q2, q3 = np.percentile(x, [25, 50, 75])
    return f"{q2:.1f} ({q1:.1f} to {q3:.1f})"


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
if not SLOW:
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
print("Step 6. AUC change on Vanguri when the matching records are left out of training (2,000 resamples of the test records)"
      " [replaced by Step 15, which the paper uses]")
print(f"  records: {len(y_all)}, responders: {y_all.sum()}")
print(f"  AUC trained with matching records: {auc_with:.3f}, without: {auc_without:.3f}")
print(f"  change (with minus without): {auc_with - auc_without:.3f} (95% interval {low:.3f} to {high:.3f})")

# ---- Step 7. AUC on matching records and on the rest ----
print("Step 7. AUC on Vanguri records that match training and on the rest (2,000 resamples each)"
      " [replaced by Step 16, which the paper uses]")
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

# =====================================================================================
# Steps 10 to 17 were added later. Each has its own random numbers, so nothing printed
# above changes and no step depends on the order of the others.
# =====================================================================================
v_msk1 = vanguri[in_msk1].reset_index(drop=True)
m_msk1 = msk1.iloc[match_msk1[:, in_msk1].argmax(axis=0)].reset_index(drop=True)

# ---- Step 10. The main rule without TMB ----
rng10 = np.random.default_rng(10)
found = find_matches(training, vanguri, tmb=None).any(axis=0).sum()
by_chance = [find_matches(training, vanguri, rng10.permutation(vanguri.FCNA.values), tmb=None).any(axis=0).sum()
             for _ in range(1000)]
print("Step 10. Vanguri records matching training under the main rule without TMB (chance: 1,000 shuffles)")
print("  rule | genome altered within | TMB within | albumin within | matches | chance average | chance most")
print(f"  main rule without TMB | 0.0002 | not used | 0.1 | {found} | {np.mean(by_chance):.1f} | {max(by_chance)}")
# The main rule tests the genome difference as <= 0.0002 exactly. Two values 0.0002 apart can fall just outside
# that in the computer's arithmetic. This line shows what an allowance of 1e-9 on that tolerance changes.
print(f"  with a rounding allowance of 1e-9 on the genome tolerance: main rule without TMB "
      f"{find_matches(training, vanguri, genome=0.0002 + tiny, tmb=None).any(axis=0).sum()}, "
      f"main rule {find_matches(training, vanguri, genome=0.0002 + tiny).any(axis=0).sum()}")

# ---- Step 11. Controls that cannot contain the same patients ----
# Vanguri is a lung cancer cohort. A record of another cancer type cannot be the same patient with
# the same tumour, so any match with these records shows how often the rule matches by coincidence.
print("Step 11. Main rule between Vanguri and records that are not lung cancer")
print("  control | records compared | Vanguri records with a match | control records matched")
for name, d in [("Chowell, other cancer types", load_other("Chowell_train", "Chowell_test")),
                ("MSK1, other cancer types", load_other("MSK1")),
                ("MSK2", load_other("MSK2"))]:
    found = find_matches(d, vanguri)
    print(f"  {name} | {len(d)} | {found.any(axis=0).sum()} of {len(vanguri)} | {found.any(axis=1).sum()} of {len(d)}")
print(f"  lung cancer records in the MSK2 sheet: {len(load('MSK2'))}")

# ---- Step 12. Where matched pairs disagree, how far apart are the two values? ----
print("Step 12. How far apart the values of matched pairs are")
closeness("Vanguri and training", v, t)
closeness("Vanguri and MSK1", v_msk1, m_msk1)
print(f"  Vanguri NLR column equal to 2 x NLR_original: {int(np.isclose(vanguri.NLR, 2 * vanguri.NLR_original).sum())} of {len(vanguri)}")

# ---- Step 13. Missing values in the four fields used for matching ----
print("Step 13. Records with a missing value in the fields used for matching")
print("  cohort | records | share of genome altered | TMB | albumin | sex")
for name, d in [("training", training), ("Vanguri", vanguri), ("MSK1", msk1), ("Shim", shim), ("Ravi", ravi),
                ("Chowell, other cancer types", load_other("Chowell_train", "Chowell_test")),
                ("MSK1, other cancer types", load_other("MSK1")), ("MSK2", load_other("MSK2"))]:
    print(f"  {name} | {len(d)} | " + " | ".join(str(int(d[c].isna().sum())) for c in ["FCNA", "TMB", "Albumin", "Sex"]))

# ---- Step 14. Matching and non-matching Vanguri records compared ----
# Sex is coded 0 or 1 in the data file. Code 0 is taken as female because Table 1 of the LORIS paper
# gives 134 female and 112 male participants for Vanguri, and the file has 134 records with code 0.
print("Step 14. Vanguri records that match training and those that do not (median with quartiles in brackets)")
print("  characteristic | matching training | not matching training")
pair = [vanguri[in_training], vanguri[~in_training]]
def row(label, f):
    print(f"  {label} | " + " | ".join(f(d) for d in pair))
row("records", lambda d: str(len(d)))
row("responders", lambda d: f"{d.Response.sum()} of {len(d)}")
row("age in years", lambda d: middle(d.Age))
row("female (Sex code 0)", lambda d: f"{(d.Sex == 0).sum()} of {len(d)}")
row("PD-L1 recorded", lambda d: f"{d['PDL1_TPS(%)'].notna().sum()} of {len(d)}")
row("PD-L1 percent, where recorded", lambda d: middle(d["PDL1_TPS(%)"]))
row("TMB", lambda d: middle(d.TMB))
row("prior therapy", lambda d: f"{(d.Systemic_therapy_history == 1).sum()} of {len(d)}")
for panel in sorted(vanguri["Gene Panel"].unique()):
    row(f"sequencing panel {panel}", lambda d: f"{(d['Gene Panel'] == panel).sum()} of {len(d)}")
print(f"  sex codes in all Vanguri records: code 0: {(vanguri.Sex == 0).sum()}, code 1: {(vanguri.Sex == 1).sum()}")

# ---- Step 15. AUC change from retraining, paired bootstrap with 10,000 resamples ----
# As in Step 6, the two fits are fixed and the test records are resampled. Both fits score the same
# resampled records, so the interval is for the paired difference.
draws = resample(y_all, [retrained["with"], retrained["without"]], n=10000, random=np.random.default_rng(15))
low, high = np.percentile(draws[:, 0] - draws[:, 1], [2.5, 97.5])
print("Step 15. AUC change on Vanguri when the matching records are left out of training (paired bootstrap, 10,000 resamples)")
print(f"  records: {len(y_all)}, responders: {y_all.sum()}")
for k, name in enumerate(["with", "without"]):
    one_low, one_high = np.percentile(draws[:, k], [2.5, 97.5])
    print(f"  AUC trained {name} matching records: {roc_auc_score(y_all, retrained[name]):.3f} "
          f"(95% interval {one_low:.3f} to {one_high:.3f})")
print(f"  change (with minus without): {auc_with - auc_without:.3f} (95% interval {low:.3f} to {high:.3f})")

# ---- Step 16. AUC on matching records and on the rest, 10,000 resamples ----
# The two groups hold different records, so they are resampled separately and the gap is not paired.
print("Step 16. AUC on Vanguri records that match training and on the rest (10,000 resamples each)")
print("  model | group | records | responders | AUC | 95% interval")
rng16 = np.random.default_rng(16)
big = {name: resample(y, scores, n=10000, random=rng16) for name, (y, scores, _) in groups.items()}
for j, model in enumerate(["LORIS", "TMB + PD-L1"]):
    aucs = {}
    for name, (y, scores, _) in groups.items():
        aucs[name] = roc_auc_score(y, scores[j])
        low, high = np.percentile(big[name][:, j], [2.5, 97.5])
        print(f"  {model} | {name} | {len(y)} | {y.sum()} | {aucs[name]:.2f} | {low:.2f} to {high:.2f}")
    low, high = np.percentile(big["matching"][:, j] - big["rest"][:, j], [2.5, 97.5])
    print(f"  {model} | gap (matching minus rest) | | | {aucs['matching'] - aucs['rest']:.2f} | {low:.2f} to {high:.2f}")

# ---- Step 17. What this was run on ----
print("Step 17. Versions")
print(f"  LORIS repository: {LORIS_URL} at commit {LORIS_COMMIT}")
print(f"  SHA-256 of the data file: {hashlib.sha256(Path(DATA).read_bytes()).hexdigest()}")
print(f"  Python {platform.python_version()}, numpy {np.__version__}, pandas {pd.__version__}, "
      f"scikit-learn {sklearn.__version__}, matplotlib {plt.matplotlib.__version__}, openpyxl {openpyxl.__version__}")

# ---- Step 18. Matching records and the rest, scored by models that never saw the matching records ----
# The scores in Step 16 come from models trained on data that contain the matching records. Here both
# models are refitted on the training data without them, then score the same two groups.
print("Step 18. AUC on Vanguri records that match training and on the rest, scored by models refitted "
      "without the matching records (10,000 resamples each)")
print("  model | group | records | responders | AUC | 95% interval")
training_without = ready(training[~match.any(axis=1)])
print(f"  training records used for refitting: {len(training_without)}")
refitted = [("five inputs, refitted without matching records", train(training_without, FEATURES)),
            ("TMB + PD-L1, refitted without matching records", train(training_without, ["TMB", "PDL1_TPS(%)"]))]
rng18 = np.random.default_rng(18)
parts = {}
for name, d in [("matching", vanguri[in_training]), ("rest", vanguri[~in_training])]:
    d = ready(d)
    scores = [model(d) for _, model in refitted]
    parts[name] = (d.Response.values, scores, resample(d.Response.values, scores, n=10000, random=rng18))
for j, (model, _) in enumerate(refitted):
    aucs = {}
    for name, (y, scores, draws) in parts.items():
        aucs[name] = roc_auc_score(y, scores[j])
        low, high = np.percentile(draws[:, j], [2.5, 97.5])
        print(f"  {model} | {name} | {len(y)} | {y.sum()} | {aucs[name]:.2f} | {low:.2f} to {high:.2f}")
    low, high = np.percentile(parts["matching"][2][:, j] - parts["rest"][2][:, j], [2.5, 97.5])
    print(f"  {model} | gap (matching minus rest) | | | {aucs['matching'] - aucs['rest']:.2f} | {low:.2f} to {high:.2f}")

# ---- Step 19. Two facts about the data file that the paper states ----
# Read from the whole sheet, before any cancer type is selected.
print("Step 19. Record numbering and decimal places, per sheet of the data file")
print("  sheet | records | SAMPLE_ID runs from 1 to the number of records, in order | most decimal places in share of genome altered")
for sheet in ["Chowell_train", "Chowell_test", "MSK1", "MSK2", "Vanguri_NSCLC"]:
    d = pd.read_excel(DATA, sheet_name=sheet)
    in_order = list(d.SAMPLE_ID) == list(range(1, len(d) + 1))
    places = next(k for k in range(12) if np.allclose(d.FCNA.round(k), d.FCNA, rtol=0, atol=1e-12))
    print(f"  {sheet} | {len(d)} | {'yes' if in_order else 'no'} | {places}")

# ---- Step 20. LORIS and the two-input model on the non-matching records, to three decimals ----
# The same records and scores as the last row of Step 2, printed with one more decimal so that the
# difference can be checked by hand. The interval of the difference is the one printed in Step 2.
d = ready(vanguri[~in_training])
auc_loris, auc_two = roc_auc_score(d.Response, loris(d)), roc_auc_score(d.Response, two_markers(d))
print("Step 20. LORIS and TMB + PD-L1 on Vanguri records not matching training, to three decimals")
print(f"  records: {len(d)}, responders: {d.Response.sum()}")
print(f"  LORIS {auc_loris:.3f}, TMB + PD-L1 {auc_two:.3f}, difference (LORIS minus TMB + PD-L1) {auc_loris - auc_two:+.3f}")

# ---- Step 21. Signed age differences in the Vanguri and MSK1 pairs ----
signed = (v_msk1.Age - m_msk1.Age).round().astype(int).value_counts().sort_index()
print("Step 21. Age in the Vanguri record minus age in the MSK1 record, in whole years (pairs at each)")
print("  " + ", ".join(f"{years:+d} years: {n}" if years else f"0 years: {n}" for years, n in signed.items()))
print(f"  Vanguri record older: {int(signed[signed.index > 0].sum())}, same age: {int(signed.get(0, 0))}, "
      f"MSK1 record older: {int(signed[signed.index < 0].sum())}, pairs: {int(signed.sum())}")

# ---- Step 22. The tolerances of the main rule as the code applies them ----
coded = {k: p.default for k, p in inspect.signature(find_matches).parameters.items() if k in ("genome", "tmb", "albumin")}
print("Step 22. Tolerances of the main rule as written in the code")
print(f"  share of genome altered {coded['genome']}, TMB {coded['tmb']}, albumin {coded['albumin']}")
print("  TMB and albumin are recorded to 1 decimal place at most in these sheets: "
      + ", ".join(f"{sheet} {'yes' if all(np.allclose(x[c].dropna().round(1), x[c].dropna(), rtol=0, atol=1e-12) for c in ['TMB', 'Albumin']) else 'no'}"
                  for sheet, x in [("training", training), ("Vanguri", vanguri), ("MSK1", msk1)]))

# ---- Step 23. Records in the immunotherapy cohort sheets of the data file ----
sheets = ["Chowell_train", "Chowell_test", "MSK1", "MSK2", "Kato_panCancer", "Shim_NSCLC", "Vanguri_NSCLC",
          "Ravi_NSCLC", "Pradat_panCancer"]
sizes = [len(pd.read_excel(DATA, sheet_name=sheet)) for sheet in sheets]
print("Step 23. Records in each immunotherapy cohort sheet of the data file, all cancer types")
print("  " + ", ".join(f"{sheet} {n}" for sheet, n in zip(sheets, sizes)))
print(f"  sum over the {len(sheets)} sheets: {sum(sizes):,}")

# ---- Step 24. Interval for LORIS minus the two-input model on the non-matching records ----
# The same records and scores as Step 20. Both scores are computed on each resample, so the interval
# is for the paired difference. It replaces the two-decimal interval in the last row of Step 2.
d = ready(vanguri[~in_training])
draws = resample(d.Response.values, [loris(d), two_markers(d)], n=10000, random=np.random.default_rng(24))
low, high = np.percentile(draws[:, 0] - draws[:, 1], [2.5, 97.5])
print("Step 24. LORIS minus TMB + PD-L1 on Vanguri records not matching training (paired bootstrap, 10,000 resamples)")
print(f"  records: {len(d)}, responders: {d.Response.sum()}")
print(f"  difference (LORIS minus TMB + PD-L1): {auc_loris - auc_two:+.3f} (95% interval {low:+.3f} to {high:+.3f})")

# =====================================================================================
# Steps 25 to 30 were added after review. Each has its own random numbers.
# =====================================================================================

# ---- Step 25. Pairs the main rule leaves out because the share of genome altered is low ----
# The main rule does not match training records with a share at or below 0.001. Here the floor is
# dropped. The extra pairs are those that agree on the four values but were left out by the floor.
extra = find_matches(training, vanguri, floor=None) & ~match
pairs = np.argwhere(extra)  # one row per pair: position in training, position in Vanguri
tv, vv = training.iloc[pairs[:, 0]].reset_index(drop=True), vanguri.iloc[pairs[:, 1]].reset_index(drop=True)
complete = (tv[FEATURES + ["Response"]].notna().all(axis=1) & vv[FEATURES + ["Response"]].notna().all(axis=1)).values
print("Step 25. Main rule without the 0.001 floor: extra pairs of Vanguri and training records")
print(f"  extra pairs: {len(pairs)}, Vanguri records in them: {extra.any(axis=0).sum()}, training records in them: {extra.any(axis=1).sum()}")
print(f"  of these Vanguri records, already matched by the main rule: {(extra.any(axis=0) & in_training).sum()}")
print(f"  pairs with age within 1 year: {int(((vv.Age - tv.Age).abs() <= 1).sum())} of {len(pairs)}")
print(f"  pairs with every input recorded in both records: {int(complete.sum())} of {len(pairs)}")
within = extra & (np.abs(training.Age.values[:, None] - vanguri.Age.values[None]) <= 1)
print(f"  Vanguri records with an extra pair and age within 1 year: {within.any(axis=0).sum()}, "
      f"training records in those pairs: {within.any(axis=1).sum()}")
print("  pair | share of genome altered, Vanguri and training | TMB | albumin | age difference in whole years | every input in both")
for k in range(len(pairs)):
    print(f"  {k + 1} | {vv.FCNA[k]:.4f} and {tv.FCNA[k]:.4f} | {vv.TMB[k]} | {vv.Albumin[k]} | "
          f"{int(round(abs(vv.Age[k] - tv.Age[k])))} | {'yes' if complete[k] else 'no'}")
rng25 = np.random.default_rng(25)
low_training = (training.FCNA.values <= 0.001)[:, None]
by_chance_pairs, by_chance_records = [], []
for _ in range(1000):  # shuffle TMB among the Vanguri records, then count the pairs the floor had left out
    shuffled = find_matches(training, vanguri.assign(TMB=rng25.permutation(vanguri.TMB.values)), floor=None) & low_training
    by_chance_pairs.append(shuffled.sum())
    by_chance_records.append(shuffled.any(axis=0).sum())
print(f"  chance, 1,000 shuffles of TMB: {np.mean(by_chance_pairs):.1f} pairs on average ({max(by_chance_pairs)} at most), "
      f"{np.mean(by_chance_records):.1f} Vanguri records on average ({max(by_chance_records)} at most)")

# ---- Step 26. Refit without the 89 matching records and the extra pairs of Step 25 ----
drop = match.any(axis=1) | extra.any(axis=1)
training_strict = ready(training[~drop])
strict = train(training_strict, FEATURES)(v_all)
draws = resample(y_all, [retrained["with"], strict], n=10000, random=np.random.default_rng(26))
low, high = np.percentile(draws[:, 0] - draws[:, 1], [2.5, 97.5])
one_low, one_high = np.percentile(draws[:, 1], [2.5, 97.5])
auc_strict = roc_auc_score(y_all, strict)
print("Step 26. AUC on Vanguri when the 89 matching records and the training records of Step 25 are left out of training "
      "(paired bootstrap, 10,000 resamples) [replaced by Steps 31 to 33, which the paper uses]")
print(f"  training records left out: {drop.sum()} ({match.any(axis=1).sum()} and {(extra.any(axis=1) & ~match.any(axis=1)).sum()}), "
      f"training records with every input used for the refit: {len(training_strict)}")
print(f"  Vanguri records: {len(y_all)}, responders: {y_all.sum()}")
print(f"  AUC trained without them: {auc_strict:.3f} (95% interval {one_low:.3f} to {one_high:.3f})")
print(f"  change (trained with all records minus trained without them): {auc_with - auc_strict:.3f} "
      f"(95% interval {low:.3f} to {high:.3f})")

# ---- Step 27. Three groups of Vanguri records ----
# Matching training, matching MSK1 and matching neither, all by the main rule. Scored by the published
# formula and by the two models of Step 18, which were refitted without the 89 matching records.
print("Step 27. AUC on Vanguri records that match training, match MSK1 or match neither (10,000 resamples each)")
print("  model | group | records | responders | AUC | 95% interval")
rng27 = np.random.default_rng(27)
three = [("published formula", loris)] + refitted
for name, chosen in [("matching training", in_training), ("matching MSK1", in_msk1), ("matching neither", ~in_training & ~in_msk1)]:
    d = ready(vanguri[chosen])
    scores = [model(d) for _, model in three]
    draws = resample(d.Response.values, scores, n=10000, random=rng27)
    for j, (model, _) in enumerate(three):
        low, high = np.percentile(draws[:, j], [2.5, 97.5])
        print(f"  {model} | {name} | {len(d)} | {d.Response.sum()} | {roc_auc_score(d.Response, scores[j]):.3f} | {low:.3f} to {high:.3f}")

# ---- Step 28. The authors' training procedure, with and without the matching records ----
# LORIS script 08_4 fits the model on 10,000 random splits of the training records (80% used for fitting
# each time) and averages the scaling values and the coefficients. It uses six inputs: the five above and
# age, with age capped at 85. This step repeats that procedure in this script's own code, first on all
# training records and then without the 89 matching records, and scores the Vanguri records with each.
SIX = FEATURES + ["Age"]


def averaged_model(d, splits=10000):
    """Average of the standardised lasso logistic fits over random 80% samples of d. Returns weights per input unit."""
    d = d.assign(Age=d.Age.clip(upper=85))
    scales, coefs = [], []
    for k in range(splits):
        part, _ = train_test_split(d, test_size=1 - 0.8, random_state=k)
        scaler = StandardScaler().fit(part[SIX].values)
        fit = LogisticRegression(solver="saga", l1_ratio=1, C=0.1, class_weight="balanced", random_state=1)
        fit.fit(scaler.transform(part[SIX].values), part.Response)
        scales.append(scaler.scale_)
        coefs.append(fit.coef_[0])
    return np.mean(coefs, axis=0) / np.mean(scales, axis=0)


print("Step 28. The authors' procedure (10,000 splits, six inputs) with and without the 89 matching records"
      " [intervals replaced by Step 32, which the paper uses]")
print("  published weights (TMB, PD-L1, prior therapy, albumin, NLR): " + ", ".join(f"{w:.4f}" for w in WEIGHTS))
v_six = v_all.assign(Age=v_all.Age.clip(upper=85))
averaged = {}
for name, d in [("with", ready(training)), ("without", ready(training[~match.any(axis=1)]))]:
    weights = averaged_model(d)
    averaged[name] = v_six[SIX].values @ weights
    print(f"  trained {name} the matching records ({len(d)} records): weights " + ", ".join(f"{w:.4f}" for w in weights[:5])
          + f", age {weights[5]:.4f}")
draws = resample(y_all, [averaged["with"], averaged["without"]], n=10000, random=np.random.default_rng(28))
for k, name in enumerate(["with", "without"]):
    low, high = np.percentile(draws[:, k], [2.5, 97.5])
    print(f"  AUC on Vanguri, trained {name} the matching records: {roc_auc_score(y_all, averaged[name]):.3f} "
          f"(95% interval {low:.3f} to {high:.3f})")
low, high = np.percentile(draws[:, 0] - draws[:, 1], [2.5, 97.5])
print(f"  change (with minus without): {roc_auc_score(y_all, averaged['with']) - roc_auc_score(y_all, averaged['without']):.3f} "
      f"(95% interval {low:.3f} to {high:.3f})")

# ---- Step 29. The control matches as a rate ----
controls = [load_other("Chowell_train", "Chowell_test"), load_other("MSK1"), load_other("MSK2")]
control_pairs = sum(int(find_matches(d, vanguri).sum()) for d in controls)
control_records = sum(len(d) for d in controls)
print("Step 29. Control matches pooled over the three control sets of Step 11")
print(f"  matching pairs: {control_pairs}, control records compared: {control_records}")
print(f"  the same rate applied to the {len(training)} training records: {control_pairs / control_records * len(training):.1f} pairs")

# ---- Step 30. More characteristics of matching and non-matching Vanguri records ----
# The data file gives drug, histology, smoking and performance status as number codes without a key.
# Drug code 0 is taken as PD-1/PD-L1 because Table 1 of the LORIS paper gives 234 such participants
# for Vanguri and the file has 234 records with code 0. The other codes are shown as codes.
print("Step 30. Vanguri records that match training and those that do not: further characteristics")
print("  characteristic | matching training | not matching training")
row("albumin", lambda d: middle(d.Albumin))
row("NLR", lambda d: middle(d.NLR))
print("  share of genome altered | " + " | ".join(
    "{:.4f} ({:.4f} to {:.4f})".format(*np.percentile(d.FCNA, [50, 25, 75])) for d in pair))
for column, label in [("Drug", "drug"), ("Histology", "histology"), ("Smoking_status", "smoking status"),
                      ("Performance_status", "performance status")]:
    for code in sorted(vanguri[column].unique()):
        row(f"{label} code {code}", lambda d: f"{(d[column] == code).sum()} of {len(d)}")
print(f"  drug codes in all Vanguri records: code 0: {(vanguri.Drug == 0).sum()}, code 1: {(vanguri.Drug == 1).sum()}")
print("  no statistical test was run on any characteristic")

# ---- Step 31. The second rule: the four values and age within 1 year, for low shares of genome altered ----
# The main rule leaves out training records with a share at or below 0.001. The second rule matches
# those records if the four values agree (Step 25) and the ages are within 1 year.
second = within  # from Step 25: the extra pairs with ages within 1 year
pairs2 = np.argwhere(second)
t2, v2 = training.iloc[pairs2[:, 0]], vanguri.iloc[pairs2[:, 1]]
complete2 = t2[FEATURES + ["Response"]].notna().all(axis=1).values & v2[FEATURES + ["Response"]].notna().all(axis=1).values
age_close = np.abs(training.Age.values[:, None] - vanguri.Age.values[None]) <= 1
rng31 = np.random.default_rng(31)
by_chance = []
for _ in range(1000):  # shuffle TMB among the Vanguri records; ages stay with their records
    shuffled = find_matches(training, vanguri.assign(TMB=rng31.permutation(vanguri.TMB.values)), floor=None)
    by_chance.append((shuffled & low_training & age_close).sum())
print("Step 31. Second rule: the four values agree and ages are within 1 year, for training records at or below the 0.001 floor")
print(f"  pairs: {len(pairs2)}, Vanguri records: {second.any(axis=0).sum()}, training records: {second.any(axis=1).sum()}")
print(f"  pairs with every input recorded in both records: {int(complete2.sum())} of {len(pairs2)}")
print(f"  extra pairs of Step 25 not kept by this rule: {len(pairs) - len(pairs2)}, with age differences in whole years of "
      + " and ".join(str(int(round(abs(vv.Age[k] - tv.Age[k])))) for k in range(len(pairs)) if not second[pairs[k, 0], pairs[k, 1]]))
print(f"  chance, 1,000 shuffles of TMB: {np.mean(by_chance):.1f} pairs on average, {max(by_chance)} at most")
print(f"  Vanguri records matching training by the main rule or the second rule: {(in_training | second.any(axis=0)).sum()} of {len(vanguri)}")
print(f"  Vanguri records matched by the second rule that also match MSK1 by the main rule: {(second.any(axis=0) & in_msk1).sum()}")

# ---- Step 32. The authors' procedure, three ways ----
# As Step 28, with a third run that also leaves out the training records of the second rule.
drop_both = match.any(axis=1) | second.any(axis=1)
training_both = ready(training[~drop_both])
averaged["without both"] = v_six[SIX].values @ averaged_model(training_both)
runs = [("all training records", "with", len(ready(training))),
        ("without the 89 matching records", "without", len(ready(training[~match.any(axis=1)]))),
        (f"without the 89 and the {second.any(axis=1).sum()} of the second rule", "without both", len(training_both))]
draws = resample(y_all, [averaged[key] for _, key, _ in runs], n=10000, random=np.random.default_rng(32))
print("Step 32. The authors' procedure (10,000 splits, six inputs), trained three ways, tested on Vanguri "
      "(paired bootstrap, 10,000 resamples)")
print(f"  Vanguri records: {len(y_all)}, responders: {y_all.sum()}")
print(f"  training records left out by the third run: {drop_both.sum()}")
print("  trained on | training records with every input | AUC | 95% interval")
for k, (name, key, n) in enumerate(runs):
    low, high = np.percentile(draws[:, k], [2.5, 97.5])
    print(f"  {name} | {n} | {roc_auc_score(y_all, averaged[key]):.3f} | {low:.3f} to {high:.3f}")
for k in (1, 2):
    low, high = np.percentile(draws[:, 0] - draws[:, k], [2.5, 97.5])
    change = roc_auc_score(y_all, averaged["with"]) - roc_auc_score(y_all, averaged[runs[k][1]])
    print(f"  change, all training records minus {runs[k][0]}: {change:.3f} (95% interval {low:.3f} to {high:.3f})")

# ---- Step 33. Is the change different from removing the same number of records at random? ----
# Single fit (as Steps 1 and 15), because 1,000 repeats of the authors' procedure would take days.
# Each time, the same number of complete training records is removed at random and the model is refitted.
complete_training = ready(training)
single_both = train(training_both, FEATURES)(v_all)
print("Step 33. AUC change on Vanguri after removing complete training records at random (single fit, 1,000 times each)")
print(f"  single fit without the 89 and the second rule: AUC {roc_auc_score(y_all, single_both):.3f}, "
      f"change from all records {auc_with - roc_auc_score(y_all, single_both):.3f}")
print("  removed | complete records removed | observed change | random removal: average | middle 95% | smallest | largest "
      "| random changes at least as large as observed")
rng33 = np.random.default_rng(33)
for name, observed, left in [("the 89 matching records", auc_with - auc_without, len(ready(training[~match.any(axis=1)]))),
                             ("the 89 and the second rule", auc_with - roc_auc_score(y_all, single_both), len(training_both))]:
    removed = len(complete_training) - left
    changes = []
    for _ in range(1000):
        keep = rng33.permutation(len(complete_training))[removed:]
        changes.append(auc_with - roc_auc_score(y_all, train(complete_training.iloc[keep], FEATURES)(v_all)))
    low, high = np.percentile(changes, [2.5, 97.5])
    print(f"  {name} | {removed} | {observed:.3f} | {np.mean(changes):.3f} | {low:.3f} to {high:.3f} | {min(changes):.3f} | "
          f"{max(changes):.3f} | {int((np.array(changes) >= observed).sum())} of 1,000")

# ---- Step 34. LORIS and the two-input model in the four test sets, to three decimals ----
# The same records and scores as Step 2, with 10,000 paired resamples. The Vanguri row uses the same
# random numbers as Step 24, so it prints the same interval.
print("Step 34. AUC of LORIS and of TMB + PD-L1 to three decimals (paired bootstrap, 10,000 resamples)")
print("  test set | records (responders) | LORIS | TMB + PD-L1 | difference (95% interval)")
rng34 = np.random.default_rng(34)
for name, d in cohorts.items():
    d = ready(d)
    y, scores = d.Response.values, [loris(d), two_markers(d)]
    draws = resample(y, scores, n=10000, random=np.random.default_rng(24) if name.startswith("Vanguri") else rng34)
    low, high = np.percentile(draws[:, 0] - draws[:, 1], [2.5, 97.5])
    auc = [roc_auc_score(y, x) for x in scores]
    print(f"  {name} | {len(y)} ({y.sum()}) | {auc[0]:.3f} | {auc[1]:.3f} | {auc[0] - auc[1]:+.3f} ({low:+.3f} to {high:+.3f})")

# ---- Step 35. How often do two records of one cohort have the same share of genome altered? ----
print("Step 35. Records above the 0.001 floor that share their share of genome altered with another record of the same cohort")
print("  cohort | records above the floor | same value as another record | within 0.0002 of another record")
for name, d in [("training", training), ("Vanguri", vanguri), ("MSK1", msk1)]:
    x = d.FCNA[d.FCNA > 0.001].values
    apart = np.abs(x[:, None] - x[None])
    np.fill_diagonal(apart, 1)
    print(f"  {name} | {len(x)} | {(apart.min(axis=1) < 1e-9).sum()} | {(apart.min(axis=1) <= 0.0002 + 1e-9).sum()}")

# ---- Step 37. Three groups of Vanguri records, with training matches counted by either rule ----
# As Step 27, but a record that matches training by the second rule is in the training group, not in
# "matching neither". The two refitted models here are fitted without the training records of both rules.
train_either = in_training | second.any(axis=0)
refitted_both = [("five inputs, refitted without the records of both rules", train(training_both, FEATURES)),
                 ("TMB + PD-L1, refitted without the records of both rules", train(training_both, ["TMB", "PDL1_TPS(%)"]))]
print("Step 37. AUC on Vanguri records that match training by either rule, match MSK1 or match neither (10,000 resamples each)")
print(f"  Vanguri records matching training by either rule: {train_either.sum()}, matching MSK1: {in_msk1.sum()}, "
      f"matching both: {(train_either & in_msk1).sum()}, matching neither: {(~train_either & ~in_msk1).sum()}")
print(f"  training records with every input used for the two refits: {len(training_both)}")
print("  model | group | records | responders | AUC | 95% interval")
rng37 = np.random.default_rng(37)
three_both = [("published formula", loris)] + refitted_both
for name, chosen in [("matching training by either rule", train_either), ("matching MSK1", in_msk1),
                     ("matching neither", ~train_either & ~in_msk1)]:
    d = ready(vanguri[chosen])
    scores = [model(d) for _, model in three_both]
    draws = resample(d.Response.values, scores, n=10000, random=rng37)
    for j, (model, _) in enumerate(three_both):
        low, high = np.percentile(draws[:, j], [2.5, 97.5])
        print(f"  {model} | {name} | {len(d)} | {d.Response.sum()} | {roc_auc_score(d.Response, scores[j]):.3f} | {low:.3f} to {high:.3f}")

# ---- Step 38. LORIS and the two-input model on records that match no training record by either rule ----
d = ready(vanguri[~train_either])
scores = [loris(d), two_markers(d)]
draws = resample(d.Response.values, scores, n=10000, random=np.random.default_rng(38))
low, high = np.percentile(draws[:, 0] - draws[:, 1], [2.5, 97.5])
a_loris, a_two = [roc_auc_score(d.Response, x) for x in scores]
print("Step 38. LORIS and TMB + PD-L1 on Vanguri records matching no training record by either rule (paired bootstrap, 10,000 resamples)")
print(f"  records: {len(d)}, responders: {d.Response.sum()}")
print(f"  LORIS {a_loris:.3f}, TMB + PD-L1 {a_two:.3f}, difference (LORIS minus TMB + PD-L1) {a_loris - a_two:+.3f} "
      f"(95% interval {low:+.3f} to {high:+.3f})")

# ---- Step 39. The main rule inside one cohort ----
# Two records of one cohort should be two patients, so a match inside a cohort is a coincidence or a duplicate.
print("Step 39. Main rule applied inside one cohort, each record compared with every other record of that cohort")
print("  cohort | records | matching pairs | records in a matching pair")
for name, d in [("training", training), ("Vanguri", vanguri), ("MSK1", msk1)]:
    inside = find_matches(d, d)
    inside = (inside | inside.T) & ~np.eye(len(d), dtype=bool)
    print(f"  {name} | {len(d)} | {int(np.triu(inside, 1).sum())} | {int(inside.any(axis=0).sum())}")
print(f"  control records compared in Step 29, written with a comma: {control_records:,}")

# ---- Step 40. Values held back, for the pairs of the second rule ----
t2r, v2r = t2.reset_index(drop=True), v2.reset_index(drop=True)
both2 = v2r.OS_Months.notna() & t2r.OS_Months.notna()
print("Step 40. Agreement on values not used for matching, for the pairs of the second rule")
print(f"  survival within half a month, pairs with both recorded: {int(((v2r.OS_Months - t2r.OS_Months).abs() < 0.5)[both2].sum())} of {int(both2.sum())}")
print(f"  response the same: {int((v2r.Response == t2r.Response).sum())} of {len(v2r)}")
print(f"  drug class the same: {int((v2r.Drug == t2r.Drug).sum())} of {len(v2r)}")

# ---- Step 36. Random removal with the authors' procedure (slow, see the note at the top) ----
if SLOW:
    from joblib import Parallel, delayed
    removed = len(complete_training) - len(ready(training[~match.any(axis=1)]))
    rng36 = np.random.default_rng(36)
    keeps = [rng36.permutation(len(complete_training))[removed:] for _ in range(REPEATS)]
    weights = Parallel(n_jobs=-1)(delayed(averaged_model)(complete_training.iloc[keep]) for keep in keeps)
    auc_all = roc_auc_score(y_all, averaged["with"])
    observed = auc_all - roc_auc_score(y_all, averaged["without"])
    changes = np.array([auc_all - roc_auc_score(y_all, v_six[SIX].values @ w) for w in weights])
    low, high = np.percentile(changes, [2.5, 97.5])
    SAVED.write_text("\n".join([
        f"complete training records removed at random each time: {removed}, repeats: {REPEATS}",
        f"observed change when the 89 matching records are removed: {observed:.3f}",
        f"change after random removal: average {changes.mean():.3f}, middle 95% {low:.3f} to {high:.3f}, "
        f"smallest {changes.min():.3f}, largest {changes.max():.3f}",
        f"random changes at least as large as observed: {int((changes >= observed).sum())} of {REPEATS}"]) + "\n")
print("Step 36. AUC change on Vanguri after removing complete training records at random, with the authors' procedure")
if SAVED.exists():
    print("  saved output of: python check.py LORIS/02.Input/AllData.xlsx --authors-random")
    for line in SAVED.read_text().splitlines():
        print("  " + line)
else:
    print("  not run yet. Run: python check.py LORIS/02.Input/AllData.xlsx --authors-random")
results_file.close()
