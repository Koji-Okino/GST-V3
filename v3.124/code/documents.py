"""Check the two texts, metadata, order counts and optional predecessor ZIP."""
import limit
import hashlib
import json
import re
import sys
import zipfile
from collections import Counter
from pathlib import Path

from new import root, orders
from mirror import reflection


def read(name):
    return (root / name).read_text(encoding="utf-8")


en, ja, meta = map(read, ("paper.tex", "PROOF_ja.md", "ZENODO.md"))
displays = re.findall(r"\\\[\n(.*?)\n\\\]", en, re.S)
assert len(displays) == 23 and displays == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert all(d.endswith(r"\tag{" + str(i) + "}") for i, d in enumerate(displays, 1))
assert en.count(r"\sect{") == len(re.findall(r"^## [1-5]　", ja, re.M)) == 5
assert re.findall(r"\\key\{(Theorem [0-9]|Lemma [0-9]|Corollary)\.\}", en) == [
    "Theorem 1", "Lemma 1", "Lemma 2", "Theorem 2", "Corollary"]
assert re.findall(r"\*\*(定理[0-9]|補題[0-9]|系)\*\*", ja) == [
    "定理1", "補題1", "補題2", "定理2", "系"]
assert "PREPRINT" in en and "確定版" in ja
assert "Section 4, just after (31)" in en and "第4節の式(31)直後" in ja
assert "$j$ to be a nonnegative integer" in en and "非負整数 $j$" in ja

name = "data/remaining123.json"
data = (root / name).read_bytes()
assert hashlib.sha256(data).hexdigest() == "467ed9d47f0e844a388e5cdc099c2b8e95c177c603c7b12e1ed0adb2e092d58f"
if len(sys.argv) == 2:
    previous = Path(sys.argv[1])
    assert hashlib.sha256(previous.read_bytes()).hexdigest() == "28445d95237c2b1f814fb57a51d0bd26b0f5b4c910ed54c3c5ce5f08f421b4a2"
    with zipfile.ZipFile(previous) as z:
        assert z.read(name) == data
        assert z.read("code/cubics122.py") == (root / "code/cubics122.py").read_bytes()
    print("Verified the v3.123 ZIP digest and both inherited files byte for byte.")
else:
    assert len(sys.argv) == 1

left = json.loads(read("data/remaining124.json"))
trees = json.loads(read("data/trees124.json"))
assert len(orders) == 83 and len(left) == 38 and len(trees) == 44
direct = {i for i, _ in trees}
assert len(direct) == 44 and 44 in direct and 18 not in direct
assert orders[18] == [2, *reflection(*orders[44][1:])]
assert [row for i, row in enumerate(orders) if i not in direct | {18}] == left
for table, values in [(orders, [6,43,13,6,7,8]),
                      ([orders[i] for i, _ in trees], [6,7,12,6,6,7]),
                      ([orders[18]], [0,1,0,0,0,0]),
                      (left, [0,35,1,0,1,1])]:
    c = Counter(r for r, w, d in table)
    assert [c[x] for x in [1,2,4,5,7,8]] == values
    assert "&".join(map(str, values + [sum(values)])) in displays[13]
assert Counter(len(w) for r, w, d in left) == {7:35,9:3}
assert all(str(r) + r"&\mathtt{" + w + "}&" + d in displays[2]
           for r, w, d in left if len(w) == 9)
row2 = {(w,d) for r, w, d in left if r == 2}
assert len(row2) == 35 and {reflection(*p) for p in row2} == row2
assert {p for p in row2 if reflection(*p) == p} == {
    ("AGNokbM","NO"), ("AlGkIbM","IL"), ("AoGkNbM","NO")}
assert len({d for r, w, d in left}) == 15

assert meta.split("\n\n", 1)[0].splitlines() == [
    "Version: v3.124", "Publication date: 2026-12-23", "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25530320", "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC", "ORCID: 0009-0003-9273-9813"]
assert re.findall(r"^## (.*)$", meta, re.M) == ["Title","Description","Keywords","References"]
assert meta.split("## Description\n\n")[1].split("\n\n## Keywords")[0] == en.split(
    r"\subhead{Abstract}")[1].split(r"\subhead{Two questions}")[0].strip()
reference = meta.split("## References\n\n")[1].strip()
assert reference.startswith("1. ") and "\n" not in reference and reference in ja
assert reference[3:].replace("—", "---").replace(
    "DOI 10.5281/zenodo.25530280", r"\bref{10.5281/zenodo.25530280}") in en
print("Matched 23 displays, five sections, two theorems, two lemmas and one corollary.")
print("Verified input digest, reflection, counts, exceptional orders, metadata and reference.")
