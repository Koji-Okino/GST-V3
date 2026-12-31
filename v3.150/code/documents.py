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
    "Version: v3.150",
    "Publication date: 2026-12-26",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25626481",
    "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813",
]
assert title.startswith("Generative Structural Theory v3.150 — ")
for t in [
    "pdftitle={" + title + "}",
    "pdfkeywords={" + keys + "}",
    "pdfsubject={DOI 10.5281/zenodo.25626481}",
    "pdfauthor={Koji Okino}",
    "26 December 2026",
    "PREPRINT",
    desc,
]:
    assert t in src, t
assert title in ja and "2026年12月26日" in ja and "確定版" in ja
assert src.count(r"\key{Proposition.}") == ja.count("**命題．**") == 1
assert src.count(r"\sect{") == 4 and len(re.findall(r"^## [1-5]．", ja, re.M)) == 5
assert re.findall(r"\\key\{Theorem (\d+)\.\}", src) == ["1", "2", "3", "4"]
assert re.findall(r"\*\*定理(\d+)．\*\*", ja) == ["1", "2", "3", "4"]
for t in [
    "0009-0003-9273-9813",
    "SD Lab LLC",
    "10.5281/zenodo.25626481",
    "10,933",
    "10,940",
    "964",
    "119",
    "958",
    "111101221221111",
]:
    assert all(t in text for text in (src, ja)), t
refs = refs.splitlines()
assert len(refs) == 7
for i, (line, v) in enumerate(zip(refs, [121, 143, 145, 146, 147, 148, 149]), 1):
    assert line in ja
    assert line.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — "
    )
    work, doi = line.split(" DOI ")
    assert re.fullmatch(r"10\.5281/zenodo\.\d{8}", doi)
    assert f"[{i}] " + work.split(". ", 1)[1] + r" \bref{" + doi + "}" in src
    assert f"[{i}," in src or f"[{i}]" in src.split(r"\sect{References")[0]
print("Metadata, abstract, seven references, five sections, four theorems and one proposition verified.")
eq = re.findall(r"\\\[\n(.*?)\n\\\]", src, re.S)
assert eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert len(eq) == src.count(r"\tag{") == ja.count(r"\tag{") == 68
for i, s in enumerate(eq, 1):
    assert s.endswith(r"\tag{" + str(i) + "}")
print("All 68 numbered displays agree in order and content.")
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
guide = [(1, 1, 11, 2, 5), (2, 12, 23, 6, 11), (3, 24, 52, 12, 23), (4, 53, 68, 24, 30)]
for i, a, b, p, q in guide:
    assert any(
        row.startswith(f"{i}&") and f"&({a})--({b})&{p}--{q}" in row
        for row in src.splitlines()
    )
    assert any(
        row.startswith(f"| {i} |") and f"| ({a})～({b}) | {p}～{q} |" in row
        for row in ja.splitlines()
    )
assert "01,01" in src and "01,01" in ja
assert "173&7&119&7" in eq[-2]
assert "111101221221111&12," in eq[-1]
print("Both guides, projection counts and list of the remaining centers verified.")
