"""Compare bibliographic entries, abstracts and all numbered displays."""

import limit
from pathlib import Path
from hashlib import sha256
import re

root = Path(__file__).resolve().parents[1]
src, ja, meta = [
    (root / k).read_text("utf-8") for k in ("paper.tex", "PROOF_ja.md", "ZENODO.md")
]
assert re.findall(r"^## (.+)$", meta, re.M) == [
    "Title",
    "Description",
    "Keywords",
    "References",
]
block, title, desc, keys, refs = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
assert block.splitlines() == [
    "Version: v3.151",
    "Publication date: 2026-12-26",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25626492",
    "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813",
]
assert title.startswith("Generative Structural Theory v3.151 — ")
for t in [
    "pdftitle={" + title + "}",
    "pdfkeywords={" + keys + "}",
    "pdfsubject={DOI 10.5281/zenodo.25626492}",
    "pdfauthor={Koji Okino}",
    "26 December 2026",
    "PREPRINT",
    desc,
]:
    assert t in src, t
assert title in ja and "2026年12月26日" in ja and "確定版" in ja
assert src.count(r"\key{Corollary.}") == ja.count("**系．**") == 1
assert src.count(r"\sect{") == 5 and len(re.findall(r"^## [1-5]．", ja, re.M)) == 5
assert re.findall(r"\\key\{Theorem (\d+)\.\}", src) == ["1", "2", "3", "4"]
assert re.findall(r"\*\*定理(\d+)．\*\*", ja) == ["1", "2", "3", "4"]
for t in [
    "0009-0003-9273-9813",
    "SD Lab LLC",
    "10.5281/zenodo.25626492",
    "10,940",
    "964",
    "1134",
    "958",
    "11,652",
    "111101221221111",
]:
    assert all(t in text for text in (src, ja)), t
refs = refs.splitlines()
assert len(refs) == 5
for i, (line, v) in enumerate(zip(refs, [143, 146, 148, 149, 150]), 1):
    assert line in ja
    assert line.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — "
    )
    work, doi = line.split(" DOI ")
    assert re.fullmatch(r"10\.5281/zenodo\.\d{8}", doi)
    assert f"[{i}] " + work.split(". ", 1)[1] + r" \bref{" + doi + "}" in src
    assert f"[{i}," in src or f"[{i}]" in src.split(r"\sect{References")[0]
print("Metadata, abstract, five references, five sections, four theorems and one corollary verified.")
eq = re.findall(r"\\\[\n(.*?)\n\\\]", src, re.S)
assert eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert len(eq) == src.count(r"\tag{") == ja.count(r"\tag{") == 55
for i, s in enumerate(eq, 1):
    assert s.endswith(r"\tag{" + str(i) + "}")
print("All 55 numbered displays agree in order and content.")
print("Display digest", sha256("\n\n".join(eq).encode()).hexdigest())
cmd = "python -B code/replay.py --full"
assert src.count(cmd) == 1 and ja.count(cmd) == 1
assert cmd in src.splitlines() and "    " + cmd in ja.splitlines()
assert (
    sha256((root / "data/profiles143.txt").read_bytes()).hexdigest()
    == "a45245ac774eba243d424b990b6ce3081685ce012f90563924be989529d6a2ed"
)
assert len(set((root / "data/profiles143.txt").read_text().splitlines())) == 964
print("Verified 964 inherited profiles and full replay command.")
guide = [(1,1,17,2,9),(2,18,29,10,14),(3,30,42,15,18),(4,43,55,19,23)]
for i, a, b, p, q in guide:
    assert any(
        row.startswith(f"{i}&") and f"&({a})--({b})&{p}--{q}" in row
        for row in src.splitlines()
    )
    assert any(
        row.startswith(f"| {i} |") and f"| ({a})～({b}) | {p}～{q} |" in row
        for row in ja.splitlines()
    )
import json
for row in map(json.loads,(root/"data/choices151.jsonl").read_text().splitlines()):
    marks = ["0"*n0+"1"*n1 for _,_,n0,n1,_ in row["marks"]]
    line = "&".join([row["profile"],"".join(map(str,row["center"]))+("^*" if row["reflection"] else ""),marks[0]]+[",".join(marks[j:j+3]) for j in (1,4,7)])
    assert line in eq[47]
assert "76&48&78&78&68&92&38" in eq[53]
assert "421&348&449&449&366&344&339" in eq[53]
print("Both guides, seven height rows and two gcd-degree lists verified.")

# Cross-check the extra numerical details in the two proofs and the logs.
scale = (root / "results/scale151.log").read_text("utf-8").splitlines()
specialized = [tuple(map(int, t.split()[-3:])) for t in scale if t.startswith("Last test ")]
assert specialized == [(74,67,0),(75,68,0),(62,56,0),(61,55,4),(75,68,2)]
for a, b, _ in specialized:
    assert all(f"({a},{b})" in t for t in (src, ja))
assert all(r"(u,m,n)\mapsto(-u,n,m)" in t for t in (src, ja))
logs = (root / "results/rank151.log").read_text("utf-8")
normal, reverse = logs.split("Reversed input rows before pivot selection.")
for log, numbers in ((normal,"421,348,449,449,366,344,339"), (reverse,"399,358,430,430,361,348,338")):
    assert ",".join(re.findall(r"gcd (\d+) no admissible roots", log)) == numbers
    assert all(numbers.replace(",", "&" if log == normal else ",") in t for t in (src, ja))
assert "k-orders 2, 6, 6" in (root / "results/even151.log").read_text("utf-8")
assert all("$2,6,6$" in t for t in (src, ja))
print("Checked the excluded k=0, reflection, five degree pairs and both row orders.")
