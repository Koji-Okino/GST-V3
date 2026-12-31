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
assert len(eq) == 46 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert all(r"\tag{" + str(i) + "}" in e for i, e in enumerate(eq, 1))
assert re.findall(r"^## (.*)$", meta, re.M) == [
    "Title",
    "Description",
    "Keywords",
    "References",
]
head, title, desc, keywords, ref = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
assert title in tex and keywords in tex
abstract = tex.split(r"\subhead{Abstract}", 1)[1].split(r"\panel{", 1)[0].strip()
assert abstract.replace("$S_{16}$", "S16") == desc
refs = ref.split("\n\n")
assert len(refs) == 2 and ref in ja
for i, (entry, ver, pid) in enumerate(
    zip(refs, ("155", "144"), ("25626571", "25603243")), 1
):
    assert entry.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{ver} "
    )
    body, doi = entry[3:].split(" DOI ")
    assert doi == "10.5281/zenodo." + pid
    assert body + r" \bref{" + doi + "}" in tex
assert re.findall(r"\\key\{Theorem (\d+)\.", tex) == ["1", "2", "3"]
assert len(re.findall(r"^\\sect\{", tex, re.M)) == 7
headers = re.findall(r"^\*\*([^*]+)\*\*", ja, re.M)
assert len(headers) == 3 and [s[-1] for s in headers] == ["1", "2", "3"]
assert len(set(s[:-1] for s in headers)) == 1
assert "0009-0003-9273-9813" in ja and "2026" in ja
assert all("10.5281/zenodo.25633704" in z for z in [tex, ja, meta])
# Compare all 35 integers with the table from which construction.py starts.
rows = [
    [int(t) for t in line.split(",")]
    for line in (root / "data/coefficients.txt")
    .read_text(encoding="ascii")
    .splitlines()
]
assert [len(row) for row in rows] == [17, 9, 9]
src = eq[7].split("m:")[1].split(r"\end")[0]
parts = re.split(r"[nl]:", src)
assert [[int(s) for s in re.findall(r"-?\d+", part)] for part in parts] == rows
assert head.splitlines() == [
    "Version: v3.156",
    "Publication date: 2026-12-27",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25633704",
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
print(
    "46 matching displays, 35 integers, deposit metadata, 2 references and 3 input tables verified."
)


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 15
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25633704"
        assert [e[2] for e in pdf.get_toc()] == [2, 3, 4, 6, 8, 11, 15]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25633704",
            "https://doi.org/10.5281/zenodo.25626571",
            "https://doi.org/10.5281/zenodo.25603243",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "27 December 2026" in page
            and "v3.156" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert "".join(desc.split()) in "".join(pages[0].split())
        assert all(
            w in pages[1]
            for w in ("210001121011323", "100000131321321", "100000311321321")
        )
        assert "000002222222220" in pages[10]
        page4 = "".join(pages[3].split()).replace("\u2212", "-")
        printed = page4.split("m:")[1].split("(8)")[0]
        assert [
            [int(s) for s in re.findall(r"-?\d+", part)]
            for part in re.split(r"[nl]:", printed)
        ] == rows
        totals = "".join(pages[-1].split())
        assert "96496354458544354373443711" in totals
        assert "95995654449544224372543698" in totals
        assert all("".join(r[3:].split()) in totals for r in refs)
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 47))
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
parser.add_argument(
    "--strict",
    action="store_true",
    help="Also verify the original two-pass TeX hash of each supplied build.",
)
parser.add_argument("builds", type=Path, nargs="*")
args = parser.parse_args()
if args.strict and not args.builds:
    parser.error("--strict requires at least one external TeX build")
pdf_name = "GST_v3.156_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
result = inspect(root / pdf_name)
print(
    "15 pages, 7 sections, 46 equation numbers, 35 printed coefficients and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "30c3a8cfe3f7411e5ca83016731fae11fd16cb4f0cbba0755e299cda001676aa"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
