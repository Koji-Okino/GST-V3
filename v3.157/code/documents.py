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
assert len(eq) == 64 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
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
assert abstract == desc
refs = ref.split("\n\n")
assert len(refs) == 3 and ref in ja
for i, (entry, ver, pid) in enumerate(
    zip(refs, ("156", "150", "151"), ("25633704", "25626481", "25626492")), 1
):
    assert entry.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{ver} "
    )
    body, doi = entry[3:].split(" DOI ")
    assert doi == "10.5281/zenodo." + pid
    assert body + r" \bref{" + doi + "}" in tex
assert re.findall(r"\\key\{Theorem (\d+)\.", tex) == ["1", "2", "3", "4"]
assert len(re.findall(r"^\\sect\{", tex, re.M)) == 7
headers = re.findall(r"^\*\*([^*]+)\*\*", ja, re.M)
assert len(headers) == 4 and [s[-1] for s in headers] == ["1", "2", "3", "4"]
assert len(set(s[:-1] for s in headers)) == 1
assert "0009-0003-9273-9813" in ja and "2026" in ja
assert all("10.5281/zenodo.25656460" in z for z in [tex, ja, meta])
assert len(re.findall(r"^## [1-7]", ja, re.M)) == 7
assert r"C'_i=2A S_i+A\sum S_i+BX" in eq[28]
assert r"E_0=2A\sum S_i+BX" in eq[28]
assert r"12u^2+63u+28" in tex and r"12u^2+63u+28" in ja
assert r"u_\pm=\frac{-63\pm5\sqrt{105}}{24}" in eq[40]
masks = ["342&299&217", "186&199&309", "185&214&295", "341&314&203"]
assert all(row in eq[43] for row in masks)
assert "9r^3-77r^2+11r-31" in eq[32] and "21r^3-41r^2+47r-19" in eq[32]
assert "2401z^3-24500z^2-6712z-484" in eq[34] and "5041z^3+940z^2+8z-4" in eq[34]
assert r"37z^{10}+382z^9+1528z^8+4569z^7+14997z^6" in eq[61]
assert r"+30597z^5+36603z^4+25875z^3+10674z^2+2385z+225" in eq[61]
assert head.splitlines() == [
    "Version: v3.157",
    "Publication date: 2026-12-27",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25656460",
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
    "64 matching displays, reconstruction formulas, 12 masks, decic, metadata, 3 references and 3 input tables verified."
)


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 23
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25656460"
        assert [e[2] for e in pdf.get_toc()] == [2, 3, 5, 8, 11, 17, 23]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25656460",
            "https://doi.org/10.5281/zenodo.25633704",
            "https://doi.org/10.5281/zenodo.25626481",
            "https://doi.org/10.5281/zenodo.25626492",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "27 December 2026" in page
            and "v3.157" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert all("{" in pages[i] for i in (9, 13))
        assert "".join(desc.split()) in "".join(pages[0].split())
        for word, i in [
            ("220000222222011", 2),
            ("000002222222220", 7),
            ("110002011333111", 16),
            ("111102000223122", 16),
        ]:
            assert word in pages[i]
        dense = ["".join(z.split()).replace("\u2212", "-") for z in pages]
        assert "9r3-77r2+11r-31" in dense[12] and "21r3-41r2+47r-19" in dense[12]
        assert all(row.replace("&", "") in dense[15] for row in masks)
        assert (
            "37z10+382z9+1528z8+4569z7+14997z6+30597z5+36603z4+25875z3+10674z2+2385z+225"
            in dense[21]
        )
        totals = dense[-1]
        assert all(
            row in totals
            for row in (
                "9635443543711",
                "9615437643675",
                "9565442243698",
                "9545436343662",
                "362881586",
                "292081151",
            )
        )
        assert all("".join(r[3:].split()) in totals for r in refs)
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 65))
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
pdf_name = "GST_v3.157_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
result = inspect(root / pdf_name)
print(
    "23 pages, 7 sections, 64 equation numbers, cubic and decic data, 12 masks and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "5e9ffef2059eb0a1581311b369d967acf8981d874450e3da988fdb495c0e3f74"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
