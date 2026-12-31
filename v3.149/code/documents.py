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
    "Version: v3.149",
    "Publication date: 2026-12-26",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25626471",
    "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813",
]
assert title.startswith("Generative Structural Theory v3.149 — ")
for t in [
    "pdftitle={" + title + "}",
    "pdfkeywords={" + keys + "}",
    "pdfsubject={DOI 10.5281/zenodo.25626471}",
    "pdfauthor={Koji Okino}",
    "26 December 2026",
    "PREPRINT",
    desc,
]:
    assert t in src, t
assert title in ja and "2026年12月26日" in ja and "確定版" in ja
assert src.count(r"\sect{") == 4 and len(re.findall(r"^## [1-5]．", ja, re.M)) == 5
assert re.findall(r"\\key\{Theorem (\d+)\.\}", src) == ["1", "2", "3", "4"]
assert re.findall(r"\*\*定理(\d+)．\*\*", ja) == ["1", "2", "3", "4"]
for t in [
    "0009-0003-9273-9813",
    "SD Lab LLC",
    "10.5281/zenodo.25626471",
    "10,821",
    "10,940",
    "249",
    "7/4",
    "855",
    "184",
]:
    assert all(t in text for text in (src, ja)), t
assert (
    "残る119射影" in ja.strip().splitlines()[-1]
    and "119 open projections" in src.split(r"\subhead{Open questions}")[-1]
)
refs = refs.splitlines()
assert len(refs) == 6
for i, (line, v) in enumerate(zip(refs, [121, 143, 145, 146, 147, 148]), 1):
    assert line in ja
    assert line.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — "
    )
    work, doi = line.split(" DOI ")
    assert re.fullmatch(r"10\.5281/zenodo\.\d{8}", doi)
    assert f"[{i}] " + work.split(". ", 1)[1] + r" \bref{" + doi + "}" in src
    assert f"[{i}," in src or f"[{i}]" in src.split(r"\sect{References")[0]
print("Metadata, abstract, six references, five sections and four theorems verified.")
eq = re.findall(r"\\\[\n(.*?)\n\\\]", src, re.S)
assert eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert len(eq) == src.count(r"\tag{") == ja.count(r"\tag{") == 43
for i, s in enumerate(eq, 1):
    assert s.endswith(r"\tag{" + str(i) + "}")
print("All 43 numbered displays agree in order and content.")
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
guide = [(1, 1, 10, 2, 6), (2, 11, 21, 7, 10), (3, 22, 28, 11, 13), (4, 29, 43, 14, 21)]
for i, a, b, p, q in guide:
    assert any(
        row.startswith(f"{i}&") and f"&({a})--({b})&{p}--{q}" in row
        for row in src.splitlines()
    )
    assert any(
        row.startswith(f"| {i} |") and f"| ({a})～({b}) | {p}～{q} |" in row
        for row in ja.splitlines()
    )
for kind, jp, marks, centers, choices in [
    ("Singleton", "単点型", 6, 65, 115),
    ("Pair", "対型", 8, 4, 4),
    ("Pair", "対型", 9, 43, 47),
    ("Pair", "対型", 10, 7, 7),
]:
    assert f"{kind}&{marks}&{centers}&{choices}" in src
    assert f"| {jp} | {marks} | {centers} | {choices} |" in ja
print("Both guides and both tables of open projections agree.")
