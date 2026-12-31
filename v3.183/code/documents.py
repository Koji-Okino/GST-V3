# The Japanese headings below are matched by Unicode code point.
"""Distribution checks, with optional comparison against fresh TeX builds."""

from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import argparse, csv, re
from collections import Counter
from hashlib import sha256
import pymupdf as fitz

base = Path(__file__).resolve().parents[1]


def read(name):
    return (base / name).read_text(encoding="utf8")


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def dense(s):
    return "".join(s.split())


def table(p):
    return list(csv.DictReader(read(p).splitlines(), delimiter="\t"))


tex = read("paper.tex")
ja = read("PROOF_ja.md")
meta = read("ZENODO.md")
readme = read("README.md")
assert re.findall(r"^## (.+)$", meta, re.M) == [
    "Title",
    "Description",
    "Keywords",
    "References",
]
head, title, desc, keys, bib = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
assert head == """Version: v3.183
Publication date: 2026-12-30
Resource type: Preprint
DOI: 10.5281/zenodo.25741498
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r"\subhead{Abstract}")[1].split(r"\subhead{Keywords}")[0].strip() == desc
refs = bib.splitlines()
records = [
    "25741470",
    "25721065",
    "25721042",
    "25716318",
    "25721083",
    "25716383",
    "25716377",
    "25707401",
    "25707388",
]
assert len(refs) == 9
for i, (ref, v, id0) in enumerate(
    zip(refs, [182, 180, 179, 176, 181, 178, 177, 175, 174], records, strict=True), 1
):
    assert ref.startswith(f"{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ")
    assert ref in ja
    name, doi = ref[3:].split(" DOI ")
    assert name + r" \bref{" + doi + "}" in tex and doi == "10.5281/zenodo." + id0

assert "Monic Recurrences" in title and "thirteen further choices" in desc
assert len(re.findall(r"^\\sect\{", tex, re.M)) == 3
assert re.findall(r"^## (\d+)", ja, re.M) == list("123")
assert re.findall(r"\\key\{Theorem (\d+)\.", tex) == list("123")
assert re.findall(r"^\*\*\u5b9a\u7406(\d+)\*\*", ja, re.M) == list("123")
assert r"\key{Proposition 1." in tex and "**\u547d\u984c1**" in ja
assert "10.5281/zenodo.25741498" in ja and "10.5281/zenodo.25741498" in readme
eq = re.findall(r"\\\[\n(.*?)\n\\\]", tex, re.S)
assert len(eq) == 56 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert re.findall(r"\\tag\{(\d+)\}", tex) == list(map(str, range(1, 56)))
assert all(line.count("$") % 2 == 0 for line in ja.splitlines())
assert all("SD Lab LLC" in t for t in (tex, ja, meta, readme))
assert all(f"[{i}," in tex for i in range(1, 10))
assert "DRAFT" not in tex and "\u521d\u7a3f" not in ja and "research_draft" not in readme
assert "PREPRINT" in tex and "\u78ba\u5b9a\u7248" in ja
assert "GST_v3.183_distribution.zip" in readme
assert "Final distribution" in readme
assert all(
    v in tex and v in ja and v in readme
    for v in ["ranks183.py", "pairing183.py", "steps183.py", "real183.py", "orders183.py", "compare183.py"]
)
print(
    "Zenodo fields, author, nine references, 55 numbered and one unnumbered display verified."
)
for name, n in {
    "gap": 445,
    "boundary": 58,
    "five": 5166,
    "seven": 29,
    "improvements": 3,
}.items():
    fname = name + "183.tsv"
    assert len(table("results/" + fname)) == n and f"| {fname} | {n} |" in readme
assert Counter(int(r["bound183"]) for r in table("results/five183.tsv")) == {
    1: 1135,
    2: 404,
    4: 2814,
    5: 172,
    6: 612,
    7: 26,
    8: 3,
}
changes = table("results/improvements183.tsv")
assert [int(r["id"]) for r in changes] == [1, 9, 32]


def choice(r):
    return "&".join([r["id"], r["profile"], r["observed"], r["a"] + "," + r["b"]])


assert all(choice(r) in eq[20] for r in changes)
assert all(
    "&".join([r["id"], r["k"], r["simple"], r["order"], "(" + r["r"] + "," + r["w"] + ")"])
    in eq[23]
    for r in changes
)
profiles = [r["profile"] for r in table("results/boundary183.tsv") if r["n"] == "15"]
assert len(profiles) == 4 and all(p in tex and p in ja for p in profiles)
for path in ["real183", "orders183"]:
    log = read("results/" + path + ".log").splitlines()
    assert log[-1] == "Total 23493 1441 5940 3814 3094 720 0"
    for s in log[-9:-1]:
        p, *counts = s.split()
        assert p + "}&" + "&".join(counts[:-1]) in eq[-2] and counts[-1] == "0"
assert read("results/compare183.log").count("exact sets checked") == 8
assert "14/14" in read("results/fourth183.log") and "1 7 14 243" in read(
    "results/ranks183.log"
)
assert "13 list tests" in read("results/lift183.log") and "5137" in read(
    "results/records183.log"
)
assert "rising zero" in read("results/residues183.log") and "After Theorem 3" in read(
    "results/census183.log"
)
pairing = read("results/pairing183.log").splitlines()
data = [tuple(map(int, line.split())) for line in pairing[1:-3]]
assert len(data) == len({row[:3] for row in data}) == 130
assert all(r == e*m-e-m-q == a*e+b*m and k == (a+1)*(b+1)
           for e, m, q, r, a, b, k in data)
assert sum(r in (3*e, 3*m, e+m) and k == 4 for e,m,q,r,a,b,k in data) == 25
assert read("results/steps183.log").splitlines()[-1] == "Total 84480 8400 76080"
assert all(name in tex and name in ja and name in readme for name in ("steps183.py", "pairing183.py"))
print("Five tables, profiles, indicator and traversal counts and eleven logs verified.")
ranges = [(2, 8), (9, 17), (18, 25)]


def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf) == 26
        assert [e[2] for e in pdf.get_toc()] == [2, 9, 18]
        assert pdf.metadata["title"] == title and pdf.metadata["keywords"] == keys
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25741498"
        assert {link["uri"] for p in pdf for link in p.get_links() if "uri" in link} == {
            *("https://doi.org/10.5281/zenodo." + d for d in records + ["25741498"]),
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        raw = "\n".join(pages)
        assert all(
            "v3.183" in v
            and "PREPRINT" in v
            and "30 December 2026" in v
            and v.split()[-2:] == ["/", str(i)]
            for i, v in enumerate(pages, 1)
        )
        assert dense(desc) in dense(pages[0])
        assert "Monic Recurrences at Semigroup Gaps" in pages[0]
        assert all(f"{a}\u2013{b}" in dense(pages[0]) for a, b in ranges)
        for i, j in enumerate([2, 9, 18], 1):
            assert "Theorem" + str(i) + "." in dense(pages[j - 1])
        assert all(p in pages[17] for p in profiles)
        assert "5137" in pages[16] and "ranks183.py" in pages[24]
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count("(") == raw.count(")") == 429
        assert all(v.count("(") == v.count(")") for v in pages)
        assert "\ufffd" not in raw and all(ord(c) >= 32 or c == "\n" for c in raw)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        assert all(78 < b[0] and b[2] < 519 for p in pdf for b in p.get_text("blocks"))
        assert re.findall(r"^\((\d+)\)$", raw, re.M) == list(map(str, range(1, 56)))
        assert "python -B code/replay.py --full" in pages[24].splitlines()
        assert "python -B code/replay.py --full" in [v.strip() for v in ja.splitlines()]
        assert all(w in pages[24] for w in ("pairing183.py", "steps183.py", "130"))
        assert "445" in pages[24] and "3814" in pages[23]
        assert all(choice(r).replace("&", "") in dense(pages[8]) for r in changes)
        links = [
            (p.number, x["uri"], tuple(x["from"]))
            for p in pdf
            for x in p.get_links()
            if "uri" in x
        ]
        assert len(links) == 11
        assert "orders183.py" in pages[24] and "compare183.py" in pages[24]
        assert "congruencesretainmultiplicities" in dense(pages[9])
        return links, [
            (
                p.get_text(),
                *[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100, 200)],
            )
            for p in pdf
        ]


parser = argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument("--strict", action="store_true")
parser.add_argument("builds", type=Path, nargs="*")
opt = parser.parse_args()
if opt.strict and not opt.builds:
    parser.error("--strict requires a fresh PDF build")
main = base / "GST_v3.183_EN.pdf"
assert list(base.rglob("*.pdf")) == [main] and digest(main) in readme
assert digest(main) == "7cf0e0898cb7c1fe26c2d0929284c71a391ef7cb4e9bc54faecd7596b939a87d"
assert "b43918de3ad0790293f86fc091f3c90fcb26d2ae1c38e1b40e40845587cb8e73" in readme
orig = inspect(main)
print(
    "26 pages, 55 numbers, 429 parenthesis pairs, links, guide, references and replay command verified."
)
for path in opt.builds:
    assert inspect(path) == orig, "Text, links or pixels differ: " + str(path)
    print("All 26 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert (
            digest(path)
            == "b43918de3ad0790293f86fc091f3c90fcb26d2ae1c38e1b40e40845587cb8e73"
        ), (
            "All content checks passed. TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File "
            + str(path)
        )
        print("Two-pass build hash matches.")
