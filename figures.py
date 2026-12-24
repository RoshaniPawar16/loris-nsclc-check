"""
Make the figures and tables of the paper from results.txt.

Run:  python figures.py
Reads results.txt (written by check.py) and writes paper/figure1.png, paper/figure2.png
and paper/tables.md. It also copies the tables into paper/paper.md, between the "tables"
markers (main tables) and the "supplement-tables" markers (supplementary tables). Every number shown is read from results.txt. Nothing is computed here.
"""
import re
from pathlib import Path

import matplotlib.pyplot as plt

BLUE, ORANGE, GREY, TEXT, SOFT = "#257de0", "#f47230", "#d9d9d9", "#191919", "#666666"
OUT = Path("paper")
OUT.mkdir(exist_ok=True)

# ---- Read results.txt into steps ----
steps: dict[int, list[str]] = {}
for line in Path("results.txt").read_text().splitlines():
    header = re.match(r"Step (\d+)\.", line)
    if header:
        current = int(header.group(1))
    steps.setdefault(current, []).append(line.strip())


def find(step: int, start: str) -> str:
    """The one line of a step that begins with the given text."""
    found = [line for line in steps[step] if line.startswith(start)]
    assert len(found) == 1, (step, start, found)
    return found[0]


def cells(step: int, start: str) -> list[str]:
    """The same line, split at the bars."""
    return [c.strip() for c in find(step, start).split("|")]


def numbers(text: str) -> list[str]:
    """Every number in a piece of text, kept as written. Digits inside a name such as MSK1 are not numbers."""
    return re.findall(r"(?<![A-Za-z\d.])-?\d+\.?\d*", text)


# ---- Figure 1. The cohorts and the two overlap counts ----
vanguri_all = numbers(find(8, "all Vanguri records"))[0]
with_training = numbers(find(8, "removed because they match a training record"))[0]
with_msk1 = numbers(find(9, "Vanguri records matching MSK1"))[0]
neither = numbers(find(9, "Vanguri records matching neither"))[0]
training_all = numbers(find(4, "training (Chowell_train"))[0]
msk1_all = numbers(find(4, "MSK1:"))[0]

fig, ax = plt.subplots(figsize=(7.2, 3.1))
bars = [  # label, total, coloured segments (count, colour, text)
    (f"Vanguri test set\n{vanguri_all} records", int(vanguri_all),
     [(int(with_training), BLUE, f"{with_training} match training"), (int(with_msk1), ORANGE, f"{with_msk1} match MSK1")],
     f"{neither} match neither"),
    (f"Training data (Chowell)\n{training_all} lung cancer records", int(training_all),
     [(int(with_training), BLUE, f"{with_training} matched by Vanguri")], ""),
    (f"MSK1 test set\n{msk1_all} lung cancer records", int(msk1_all),
     [(int(with_msk1), ORANGE, f"{with_msk1} matched by Vanguri")], ""),
]
for row, (label, total, segments, rest_text) in enumerate(bars):
    left = 0
    for k, (count, colour, text) in enumerate(segments):
        ax.barh(row, count, left=left, height=0.4, color=colour, edgecolor="white", linewidth=1.5)
        if k == 0:  # first label above the bar, second below, so they cannot collide
            ax.text(left + 3, row - 0.24, text, ha="left", va="bottom", fontsize=8, color=TEXT)
        else:
            ax.text(left + 3, row + 0.24, text, ha="left", va="top", fontsize=8, color=TEXT)
        left += count
    ax.barh(row, total - left, left=left, height=0.4, color=GREY, edgecolor="white", linewidth=1.5)
    if rest_text:
        ax.text(left + 3, row, rest_text, ha="left", va="center", fontsize=8, color=TEXT)
ax.set_yticks(range(len(bars)), [b[0] for b in bars], fontsize=8.5)
ax.set_ylim(len(bars) - 0.6, -0.7)
ax.set_xlabel("Records", fontsize=8.5, color=SOFT)
ax.tick_params(axis="x", labelsize=8, colors=SOFT)
ax.tick_params(axis="y", length=0)
ax.spines[["top", "right", "left"]].set_visible(False)
fig.savefig(OUT / "figure1.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ---- Figure 2. AUC with intervals ----
def auc_line(text: str) -> tuple[float, float, float]:
    """AUC, lower and upper end of the interval from a Step 15 line."""
    a, low, high = numbers(text.split(":", 1)[1].replace("95%", ""))[:3]
    return float(a), float(low), float(high)


n32 = numbers(find(32, "Vanguri records:"))
rows2 = [("heading", f"Authors' procedure, all Vanguri records ({n32[0]} records, {n32[1]} responders)")]
for start_text, label in [("all training records |", "Trained on all training records"),
                          ("without the 89 matching records |", "Trained without the 89 matching records"),
                          ("without the 89 and the 9 of the second rule |", "Trained without the 89 and the 9 of the second rule")]:
    c = cells(32, start_text)
    low, high = numbers(c[3])
    rows2.append((label, float(c[2]), float(low), float(high), c[2]))
for model, title in [("published formula", "LORIS, published formula"),
                     ("five inputs, refitted without the records of both rules", "Five-input model, refitted without the records of both rules"),
                     ("TMB + PD-L1, refitted without the records of both rules", "Two-input model, refitted without the records of both rules")]:
    rows2.append(("heading", title))
    for group, label in [("matching neither", "Records matching neither cohort"),
                         ("matching training by either rule", "Records matching training by either rule"),
                         ("matching MSK1", "Records matching MSK1")]:
        c = cells(37, f"{model} | {group} |")
        low, high = numbers(c[5])
        rows2.append((f"{label} ({c[2]} records, {c[3]} responders)", float(c[4]), float(low), float(high), c[4]))

fig, ax = plt.subplots(figsize=(5.2, 6.4))
ticks, labels = [], []
for y, row in enumerate(rows2):
    if row[0] == "heading":
        ax.text(-0.02, y, row[1], transform=ax.get_yaxis_transform(), ha="right", va="center",
                fontsize=8.5, fontweight="bold", color=TEXT)
        continue
    label, auc, low, high = row[:4]
    shown = row[4] if len(row) > 4 else f"{auc:.3f}"
    digits = len(shown.split(".")[1])
    ax.plot([low, high], [y, y], color=BLUE, linewidth=2, solid_capstyle="round")
    ax.plot(auc, y, "o", color=BLUE, markersize=7, markeredgecolor="white", markeredgewidth=1.2)
    ax.text(1.0, y, f"{shown} ({low:.{digits}f} to {high:.{digits}f})", ha="left", va="center", fontsize=8, color=TEXT)
    ticks.append(y)
    labels.append(label)
ax.axvline(0.5, color="#999999", linestyle=":", linewidth=1)
ax.set_yticks(ticks, labels, fontsize=8.5)
ax.set_ylim(len(rows2) - 0.4, -0.6)
ax.set_xlim(0.35, 0.98)
ax.set_xlabel("AUC for response, with 95% interval (0.5 = guessing)", fontsize=8.5, color=SOFT)
ax.tick_params(axis="x", labelsize=8, colors=SOFT)
ax.tick_params(axis="y", length=0)
ax.spines[["top", "right", "left"]].set_visible(False)
fig.savefig(OUT / "figure2.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# ---- Tables ----
# "out" holds the main tables and "sup" the supplementary tables. Both go into paper/tables.md.
out = ["# Tables", "", "Made by figures.py from results.txt. Do not edit by hand.", ""]

second = [numbers(find(31, start).split(":", 1)[1]) for start in ("pairs:", "chance, 1,000 shuffles of TMB")]
main_rule = cells(5, "main rule |")
out += ["## Table 1. Vanguri records matching a training record, and the control cohorts", "",
        "Chance is the count after shuffling one value among the Vanguri records, 1,000 times.", "",
        f"| Rule | Vanguri records matching (of {vanguri_all}) | Value shuffled | Chance, average | Chance, most |",
        "|---|---|---|---|---|",
        f"| Main rule: sex the same, TMB within {main_rule[2]}, albumin within {main_rule[3]}, share of genome altered "
        f"within {main_rule[1]} | {main_rule[4]} | Share of genome altered | {main_rule[5]} | {main_rule[6]} |",
        f"| Second rule, for training records at or below the 0.001 floor: the four values agree and ages are within 1 year "
        f"| {second[0][0]} more | TMB | {second[1][0]} | {second[1][1]} |", "",
        "Control cohorts: the main rule between Vanguri and records that are not lung cancer.", "",
        "| Control | Records compared | Vanguri records with a match | Control records matched |", "|---|---|---|---|"]
for start in ["Chowell, other cancer types", "MSK1, other cancer types", "MSK2 |"]:
    out.append("| " + " | ".join(cells(11, start)) + " |")
pooled = numbers(find(29, "matching pairs:")) + numbers(find(29, "the same rate applied"))
with_comma = find(39, "control records compared in Step 29").split(": ")[1]
out += ["", f"Pooled over the three controls there are {pooled[0]} matching pairs in {with_comma} control records. "
        f"The same rate applied to the {pooled[2]} training records gives {pooled[3]} pairs.", "",
        "Within one cohort: the main rule applied to every pair of records inside the same cohort.", "",
        "| Cohort | Records | Matching pairs | Records in a matching pair |", "|---|---|---|---|"]
for start, label in [("training |", "Training"), ("Vanguri |", "Vanguri"), ("MSK1 |", "MSK1")]:
    c = cells(39, start)
    out.append(f"| {label} | {c[1]} | {c[2]} | {c[3]} |")

out += ["", "## Table 2. Agreement of matched pairs on values not used for matching", "",
        "| Value | Rule | Vanguri and training pairs | Vanguri and MSK1 pairs |", "|---|---|---|---|"]
for field, label in [("age", "Age"), ("survival", "Survival time"), ("drug", "Drug class"), ("response", "Response"),
                     ("prior therapy", "Prior therapy"), ("PD-L1", "PD-L1"), ("NLR", "NLR")]:
    a, b = cells(9, f"Vanguri and training | {field} |"), cells(9, f"Vanguri and MSK1 | {field} |")
    out.append(f"| {label} | {a[2]} | {a[3].replace('agree ', '')} | {b[3].replace('agree ', '')} |")
for start, label in [("age difference of 2 whole years or less", "Age, 2 whole years or less"),
                     ("PD-L1 within 10 points", "PD-L1 within 10 points"),
                     ("PD-L1 rank correlation (Spearman)", "PD-L1 rank correlation (Spearman)"),
                     ("NLR rank correlation (Spearman)", "NLR rank correlation (Spearman)")]:
    a, b = [cells(12, f"{pairs} | {start}")[1].split(": ", 1)[1] for pairs in ("Vanguri and training", "Vanguri and MSK1")]
    out.append(f"| {label} | | {a} | {b} |")
for pairs in ("Vanguri and training", "Vanguri and MSK1"):
    out += ["", f"Age difference in whole years, {pairs} pairs: "
            + cells(12, f"{pairs} | age difference in whole years")[1].split(": ", 1)[1] + "."]

out += ["", "## Table 3. Vanguri records that match a training record by the main rule and those that do not", "",
        "Median with quartiles in brackets. Rows given as number codes are in Table S2.", "",
        "| Characteristic | Matching training | Not matching training |", "|---|---|---|"]
for start, label in [("records |", "Records"), ("responders |", "Responders"), ("age in years |", "Age in years"),
                     ("female (Sex code 0) |", "Female"), ("PD-L1 recorded |", "PD-L1 recorded"),
                     ("PD-L1 percent, where recorded |", "PD-L1 percent, where recorded"), ("TMB |", "TMB"),
                     ("prior therapy |", "Prior therapy"), ("sequencing panel IMPACT341 |", "Sequencing panel IMPACT341"),
                     ("sequencing panel IMPACT410 |", "Sequencing panel IMPACT410"),
                     ("sequencing panel IMPACT468 |", "Sequencing panel IMPACT468")]:
    c = cells(14, start)
    out.append(f"| {label} | {c[1]} | {c[2]} |")
more = [[x.strip() for x in line.split("|")] for line in steps[30] if line.count("|") == 2 and not line.startswith("characteristic")]
for c in more:
    if " code " not in c[0]:
        out.append(f"| {c[0][0].upper() + c[0][1:]} | {c[1]} | {c[2]} |")
codes = numbers(find(14, "sex codes in all Vanguri records").split(":", 1)[1])
out += ["", f"Note: the data file codes sex as 0 or 1 and does not say which is which. I inferred that code 0 is female. "
        f"Table 1 of the LORIS paper gives {codes[1]} female and {codes[3]} male participants for Vanguri. "
        f"The file has {codes[1]} records with code 0 and {codes[3]} with code 1.", "",
        "Note: the main rule cannot match a share of genome altered at or below 0.001. "
        "So the matching group is selected on that value by the rule.", "",
        "No statistical test was run on any characteristic."]

# ---- Supplementary tables ----
sup = ["# Supplementary tables", "",
       "## Table S1. Vanguri records matching a training record under other rules", "",
       "Sex must be the same under every rule. Chance is the count after shuffling the share of genome altered "
       "among the Vanguri records, 1,000 times.", "",
       "| Rule | Share of genome altered within | TMB within | Albumin within | Matches (of "
       f"{vanguri_all}) | Chance, average | Chance, most |", "|---|---|---|---|---|---|---|"]
for step, start, label in [(5, "main rule |", "Main rule"), (5, "identical |", "Identical values"),
                           (5, "half |", "Tolerances halved"), (5, "doubled |", "Tolerances doubled"),
                           (5, "five times wider |", "Tolerances five times wider"),
                           (5, "main rule without albumin |", "Main rule without albumin"),
                           (10, "main rule without TMB |", "Main rule without TMB")]:
    c = cells(step, start)
    sup.append(f"| {label} | " + " | ".join(c[1:]) + " |")
allowance = numbers(find(10, "with a rounding allowance").split(":", 1)[1])
sup += ["", f"With a rounding allowance of 1e-9 on the genome tolerance, the main rule gives {allowance[1]} "
        f"and the main rule without TMB gives {allowance[0]}.", "",
        "Note: under \"Identical values\", two values count as identical if they differ by less than 1e-9.", "",
        "## Table S2. Characteristics given as number codes, for the two groups of Table 3", "",
        "| Characteristic | Matching training | Not matching training |", "|---|---|---|"]
for c in more:
    if " code " in c[0]:
        sup.append(f"| {c[0][0].upper() + c[0][1:]} | {c[1]} | {c[2]} |")
drug = numbers(find(30, "drug codes in all Vanguri records").split(":", 1)[1])
sup += ["", "Note: the data file gives drug, histology, smoking status and performance status as number codes without a key. "
        "They are shown as codes.", "",
        f"Note: drug code 0 is taken as PD-1/PD-L1. Table 1 of the LORIS paper gives {drug[1]} such participants for Vanguri. "
        f"The file has {drug[1]} records with code 0 and {drug[3]} with code 1.", "",
        "## Table S3. AUC on three groups of Vanguri records, with training matches counted by either rule", "",
        "| Model | Group | Records | Responders | AUC | 95% interval |", "|---|---|---|---|---|---|"]
for model in ["published formula", "five inputs, refitted without the records of both rules",
              "TMB + PD-L1, refitted without the records of both rules"]:
    for group in ["matching neither", "matching training by either rule", "matching MSK1"]:
        c = cells(37, f"{model} | {group} |")
        sup.append("| " + " | ".join([c[0][0].upper() + c[0][1:]] + c[1:]) + " |")
sup += ["", "## Table S4. The same three groups with training matches counted by the main rule only", "",
        "The two refitted models here were fitted without the 89 records of the main rule.", "",
        "| Model | Group | Records | Responders | AUC | 95% interval |", "|---|---|---|---|---|---|"]
for model in ["published formula", "five inputs, refitted without matching records", "TMB + PD-L1, refitted without matching records"]:
    for group in ["matching neither", "matching training", "matching MSK1"]:
        c = cells(27, f"{model} | {group} |")
        sup.append("| " + " | ".join([c[0][0].upper() + c[0][1:]] + c[1:]) + " |")
sup += ["", "Note: the MSK1 group holds the same records in Tables S3 and S4. "
        "Its interval for the published formula differs a little because the resamples differ."]
(OUT / "tables.md").write_text("\n".join(out + [""] + sup) + "\n")


def inline(lines: list[str]) -> str:
    """Table headings as bold lines, for use inside the paper."""
    return "\n".join(line.replace("## Table", "**Table") + ("**" if line.startswith("## Table") else "") for line in lines)


# Copy the tables into the paper, replacing whatever sits between each pair of markers
paper = OUT / "paper.md"
if paper.exists():
    text = paper.read_text()
    for name, lines in [("tables", out[4:]), ("supplement-tables", sup[2:])]:
        start, end = f"<!-- {name}:start -->", f"<!-- {name}:end -->"
        if start in text and end in text:
            text = text.split(start)[0] + start + "\n" + inline(lines) + "\n" + end + text.split(end)[1]
    paper.write_text(text)
print("Wrote paper/figure1.png, paper/figure2.png and paper/tables.md, and updated the tables in paper/paper.md")
