import limit
import argparse
import re
import pymupdf as fitz
from pathlib import Path
from hashlib import sha256

root = Path(__file__).resolve().parents[1]
tex, ja, meta = [
    (root / n).read_text(encoding="utf8")
    for n in ["paper.tex", "PROOF_ja.md", "ZENODO.md"]
]
eq = re.findall(r"\\\[\n(.*?)\n\\\]", tex, re.S)
assert len(eq) == 22 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert all(r"\tag{" + str(i) + "}" in e for i, e in enumerate(eq, 1))
assert re.findall(r"^## (.*)$", meta, re.M) == [
    "Title",
    "Description",
    "Keywords",
    "References",
]
head, title, desc, keywords, ref = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
assert all(a in tex for a in [title, keywords, ref[3:].split(" DOI")[0]])
abstract = tex.split(r"\subhead{Abstract}", 1)[1].split(r"\panel{", 1)[0].strip()
assert abstract.replace("$S_5$", "S5") == desc
assert ref.startswith("1. Okino, K. (2026). Generative Structural Theory v3.154 ")
assert ref.endswith(" DOI 10.5281/zenodo.25626556") and "\n" not in ref
assert tex.count(r"\key{Theorem ") == 3 and tex.count(r"\key{Corollary.") == 1
headers = re.findall(r"^\*\*([^*]+)\*\*", ja, re.M)
assert len(headers) == 4 and [s[-1] for s in headers if s[-1].isdigit()] == ["1","2","3"]
assert len(set(s[:-1] for s in headers if s[-1].isdigit())) == 1
assert "0009-0003-9273-9813" in ja
assert ref in ja and all("10.5281/zenodo.25626571" in z for z in [tex, ja, meta])
assert head.splitlines() == [
    "Version: v3.155",
    "Publication date: 2026-12-27",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25626571",
    "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813",
]
for n, h in [
    (
        "allocations152",
        "7e8b1a3e25d50be17c08e79bd913d04e298fca09031f3f1efe3e030de1e33867",
    ),
    ("pencils152", "38033fbb62b0b2e0d419efdc98e798f1916a9999b42b03862c3305f51f72e7d7"),
    ("minimum153", "ec32c46f2fd4e5160729caca17c06cd07c2ffd2ee51a27f75bc2785cb33ddeee"),
]:
    assert sha256((root / "data" / (n + ".txt")).read_bytes()).hexdigest() == h
print("22 matching displays, deposit metadata, reference and 3 input tables verified.")


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 8
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25626571"
        assert [e[2] for e in pdf.get_toc()] == [2, 3, 4, 5, 6, 8]
        assert {link["uri"] for p in pdf for link in p.get_links() if "uri" in link} == {
            "https://doi.org/10.5281/zenodo.25626571",
            "https://doi.org/10.5281/zenodo.25626556",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page and "DRAFT" not in page
            and "27 December 2026" in page
            and "v3.155" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert "".join(desc.split()) in "".join(pages[0].split())
        assert "211001021032203" in pages[1]
        assert "5445843734" in "".join(pages[-1].split())
        assert "5444943725" in "".join(pages[-1].split())
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 23))
        )
        assert [z.strip() for z in pages[-1].splitlines() if "replay.py" in z] == [
            "python -B code/replay.py --full"
        ]
        return [
            (
                p.get_text(),
                *[sha256(p.get_pixmap(dpi=dpi).samples).digest() for dpi in (100, 200)],
            )
            for p in pdf
        ]


parser = argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument("--strict", action="store_true",
                    help="Also verify the original two-pass TeX hash of each supplied build.")
parser.add_argument("builds", type=Path, nargs="*")
args = parser.parse_args()
if args.strict and not args.builds:
    parser.error("--strict requires at least one external TeX build")
pdf_name = "GST_v3.155_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
result = inspect(root / pdf_name)
print("8 pages, 6 sections, 22 equation numbers and replay command verified.")
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "ce4fcb785b04259b72e1d2c4201b1c0819d1f3f89fe9a18665daba498d8f9d5c"
        assert sha256(f.read_bytes()).hexdigest() == expected, "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
