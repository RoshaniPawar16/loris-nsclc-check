"""
Scan paper/paper.md against the writing rules, and trace its numbers to results.txt.

Run:  python scan_paper.py
Prints banned words, dashes and semicolons, sentences over 30 words, words per section,
and each number in the text with the lines of results.txt that contain it.
The reference list is left out of the sentence and number checks.
"""
import re
from pathlib import Path

BANNED = ["delve", "leverage", "showcase", "comprehensive", "robust", "novel", "framework", "crucial", "seamless",
          "insights", "landscape", "cutting-edge", "state-of-the-art", "furthermore", "moreover", "notably",
          "importantly", "it is worth noting", "in conclusion", "very", "highly", "underscores", "highlights",
          "sheds light", "significant", "significantly", "invalid", "flawed", "undermines", "leakage invalidates",
          "error", "fails", "failed to", "missed", "claimed", "asserted", "same patients"]

text = Path("paper/paper.md").read_text()
before, after = text.split("## References")
references, _, rest = after.partition("\n## ")
body = before + ("\n## " + rest if rest else "")  # everything except the reference list
results = Path("results.txt").read_text().splitlines()

print("1. Banned words (whole text, references included)")
found = 0
for word in BANNED:
    for m in re.finditer(rf"(?<![\w-]){re.escape(word)}(?![\w-])", text, flags=re.I):
        found += 1
        print(f"   '{word}' at: ...{text[max(0, m.start() - 40):m.end() + 40]!r}")
for m in re.finditer(r"(^|[.!?]\s+|\n)Overall\b", text):
    found += 1
    print("   'Overall' as an opener")
print(f"   total: {found}")
title = text.splitlines()[0].lower()
print(f"   title contains leakage, flaw or fails: {any(w in title for w in ['leakage', 'flaw', 'fails'])}")

print("2. Dashes and semicolons")
print(f"   em dashes: {text.count(chr(8212))}, en dashes: {text.count(chr(8211))}, semicolons in the body: {body.count(';')}, "
      f"semicolons in the references (journal citation format): {references.count(';')}")
print(f"   spaced hyphens used as dashes in the body: {len(re.findall(r' - ', body))}")

print("3. Sentences over 30 words (body)")
long = 0
for block in body.split("\n"):
    if block.startswith(("#", "|", "![")) or not block.strip():
        continue
    for sentence in re.split(r"(?<=[.!?])\s+(?=[A-Z\[\*])", block):
        n = len(re.findall(r"[A-Za-z0-9][\w.,'%+()/-]*", sentence))
        if n > 30:
            long += 1
            print(f"   {n} words: {sentence}")
print(f"   total: {long}")

print("4. Words per section")
total = 0
for section in re.split(r"\n## ", text)[1:]:
    name, _, content = section.partition("\n")
    n = len(re.findall(r"[A-Za-z0-9][\w.,'%+()/-]*", content))
    if name not in ("References", "Statements", "Tables", "Supplementary methods and results"):
        total += n
    print(f"   {name}: {n}")
print(f"   main text (without Statements, Tables, References and the Supplement): {total}")

print("5. Numbers in the body and the lines of results.txt that contain them")
seen = []
for section in re.split(r"\n## ", body)[1:]:
    name, _, content = section.partition("\n")
    content = re.sub(r"\[\d+(, \d+)*\]", "", content)  # citation markers
    for number in re.findall(r"(?<![\w.])[-+]?\d[\d,]*\.?\d*(?:e-\d+)?%?", content):
        number = number.rstrip(".,")
        if (name, number) in seen:
            continue
        seen.append((name, number))
        plain = number.lstrip("+").rstrip("%")
        lines = [i + 1 for i, line in enumerate(results)
                 if re.search(rf"(?<![\d.]){re.escape(plain)}(?![\d]|\.\d)", line)]
        print(f"   {name} | {number} | " + (", ".join(map(str, lines[:12])) + (" ..." if len(lines) > 12 else "") if lines else "NOT IN results.txt"))
