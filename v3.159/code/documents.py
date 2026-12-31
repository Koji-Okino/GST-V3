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
assert len(eq) == 84 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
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
    zip(refs, ("158", "157", "156"), ("25656474", "25656460", "25633704")), 1
):
    assert entry.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{ver} "
    )
    body, doi = entry[3:].split(" DOI ")
    assert doi == "10.5281/zenodo." + pid
    assert body + r" \bref{" + doi + "}" in tex
assert re.findall(r"\\key\{Theorem (\d+)\.", tex) == ["1", "2", "3", "4", "5"]
assert len(re.findall(r"^\\sect\{", tex, re.M)) == 7
headers = re.findall(r"^\*\*([^*]+)\*\*", ja, re.M)
assert len(headers) == 5 and [s[-1] for s in headers] == ["1", "2", "3", "4", "5"]
assert len(set(s[:-1] for s in headers)) == 1
assert "0009-0003-9273-9813" in ja and "2026" in ja
assert all("10.5281/zenodo.25656491" in z for z in [tex, ja, meta])
assert len(re.findall(r"^## [1-7]", ja, re.M)) == 7
assert "\u78ba\u5b9a\u7248" in ja and len(ja.splitlines()) == 1009
assert "16xz" in eq[15] and "108r^3-78r^2+108r+19" in eq[28]
assert "21254415" in eq[44] and "128&64&16&3" in eq[45]
assert "361" in eq[56] and "60&10" in eq[57]
assert "3j^3-j^2+j+1" in eq[80] and "2&18&12&4&0" in eq[81]
assert "53644&43459&53603&43437" in eq[83]
assert head.splitlines() == [
    "Version: v3.159",
    "Publication date: 2026-12-27",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25656491",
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
    ("minimum159", "65072660161e351dc5ba08d379de0eeae26df64fae7c3c3dca13bbbe7f93f40e"),
    ("minimum158", "5442d987fb14e7b38cbbb27617cbdf457fa029e711719cefd29d7a135ef41023"),
    ("minimum153", "ec32c46f2fd4e5160729caca17c06cd07c2ffd2ee51a27f75bc2785cb33ddeee"),
]:
    assert sha256((root / "data" / (n + ".txt")).read_bytes()).hexdigest() == h
print(
    "84 matching displays, 1009 Japanese lines, metadata, 3 references and 5 tables verified."
)


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 36
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25656491"
        assert [e[2] for e in pdf.get_toc()] == [2, 5, 8, 14, 19, 29, 34]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25656491",
            "https://doi.org/10.5281/zenodo.25656474",
            "https://doi.org/10.5281/zenodo.25633704",
            "https://doi.org/10.5281/zenodo.25656460",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "27 December 2026" in page
            and "v3.159" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert "".join(desc.split()) in "".join(pages[0].split())
        for i, word in [
            (2, "000002222222220"),
            (13, "000002122322220"),
            (18, "000000223221222"),
            (28, "110000031232212"),
            (28, "110000013122223"),
        ]:
            assert word in pages[i]
        raw = "\n".join(pages)
        assert raw.count("(") == raw.count(")") == 705
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(x.split()) for x in pages]
        assert "53644434595360343437" in dense[34]
        assert "156106101" in dense[17] and "12864163" in dense[17]
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "--archive" in pages[-1]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 85))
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
pdf_name = "GST_v3.159_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
result = inspect(root / pdf_name)
print(
    "36 pages, 7 sections, 84 equation numbers, masks, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "43a15bb0a2cb9cdd0629e480e1e0be02c9fce21290de2a0e795a2b1088986941"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
