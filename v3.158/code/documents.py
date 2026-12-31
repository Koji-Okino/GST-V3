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
assert len(refs) == 2 and ref in ja
for i, (entry, ver, pid) in enumerate(
    zip(refs, ("157", "156"), ("25656460", "25633704")), 1
):
    assert entry.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{ver} "
    )
    body, doi = entry[3:].split(" DOI ")
    assert doi == "10.5281/zenodo." + pid
    assert body + r" \bref{" + doi + "}" in tex
assert re.findall(r"\\key\{Theorem (\d+)\.", tex) == ["1", "2", "3", "4"]
assert len(re.findall(r"^\\sect\{", tex, re.M)) == 6
headers = re.findall(r"^\*\*([^*]+)\*\*", ja, re.M)
assert len(headers) == 4 and [s[-1] for s in headers] == ["1", "2", "3", "4"]
assert len(set(s[:-1] for s in headers)) == 1
assert "0009-0003-9273-9813" in ja and "2026" in ja
assert all("10.5281/zenodo.25656474" in z for z in [tex, ja, meta])
assert len(re.findall(r"^## [1-6]", ja, re.M)) == 6
assert "\u78ba\u5b9a\u7248" in ja and len(ja.splitlines()) == 690
assert r"2h^3-2h^2+2h-3" in eq[17]
assert r"E_0=2A\sum S_i+BX" in eq[25] and r"C'_i=2A S_i+A\sum S_i+BX" in eq[25]
assert r"NK=-P\pmod {L_i}" in eq[28]
assert r"3r^2-2r+3" in eq[38] and r"3r^2-2r+3" in eq[39]
assert r"21r^3-41r^2+47r-19" in eq[42] and r"9r^3-77r^2+11r-31" in eq[45]
assert all(v in eq[47] for v in ("128&256", "256&128", "&4&8", "&8&4"))
assert "2401z^3-24500z^2-6712z-484" in eq[48] and "5041z^3+940z^2+8z-4" in eq[48]
assert "u^4-7u^3+20u^2-45u+27" in eq[58]
assert "2&8&0&13&255" in eq[63] and "1&7&1&13&255" in eq[63]
assert head.splitlines() == [
    "Version: v3.158",
    "Publication date: 2026-12-27",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25656474",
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
    ("minimum158", "5442d987fb14e7b38cbbb27617cbdf457fa029e711719cefd29d7a135ef41023"),
    ("minimum153", "ec32c46f2fd4e5160729caca17c06cd07c2ffd2ee51a27f75bc2785cb33ddeee"),
]:
    assert sha256((root / "data" / (n + ".txt")).read_bytes()).hexdigest() == h
print(
    "64 matching displays, 690 Japanese lines, metadata, 2 references and 4 tables verified."
)


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 20
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25656474"
        assert [e[2] for e in pdf.get_toc()] == [2, 3, 7, 11, 16, 19]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25656474",
            "https://doi.org/10.5281/zenodo.25633704",
            "https://doi.org/10.5281/zenodo.25656460",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "27 December 2026" in page
            and "v3.158" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert "".join(desc.split()) in "".join(pages[0].split())
        for word, i in [
            ("220000222222011", 2),
            ("000002222222220", 6),
            ("110002011131313", 15),
        ]:
            assert word in pages[i]
        raw = "\n".join(pages)
        assert raw.count("(") == raw.count(")")
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(z.split()).replace("\u2212", "-") for z in pages]
        for i, values in [
            (12, ["9r3-77r2+11r-31", "21r3-41r2+47r-19", "19r3-47r2+41r-21"]),
            (13, ["4,4,2128256", "4,4,2256128", "2,4,448", "2,4,484"]),
            (14, ["2401z3-24500z2-6712z-484", "5041z3+940z2+8z-4"]),
            (
                17,
                ["u4-7u3+20u2-45u+27", "825837763742----1510", "4476937873989++++018"],
            ),
            (
                18,
                [
                    "9615437643675",
                    "9615435243658",
                    "9545436343662",
                    "9535433743643",
                    "262881586",
                    "262081151",
                ],
            ),
            (19, ["28013255", "17113255"]),
        ]:
            assert all(v in dense[i] for v in values), (i, values)
        totals = dense[-1]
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
pdf_name = "GST_v3.158_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
result = inspect(root / pdf_name)
print(
    "20 pages, 6 sections, 64 equation numbers, cubic and quartic data, both minimum patterns and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "9affc3b287265bb915c0253fddc6ab3e45b052bf013e4a30ab006c78edc37002"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
