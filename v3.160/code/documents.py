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
assert len(eq) == 68 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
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
    zip(refs, ("159", "158", "156"), ("25656491", "25656474", "25633704")), 1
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
assert all("10.5281/zenodo.25656501" in z for z in [tex, ja, meta])
assert len(re.findall(r"^## [1-7]", ja, re.M)) == 7
assert "\u78ba\u5b9a\u7248\u30002026\u5e7412\u670828\u65e5" in ja and len(ja.splitlines()) == 805
assert "000002122320222" in eq[5] and "000002232122220" in eq[5]
assert "15r^3-29r^2+37r-7" in eq[23] and "133&12" in eq[25]
assert r"F_1=Kqrd" in eq[30] and r"\deg K\le1" in eq[30]
assert r"2Kd+bc\equiv0" in eq[33] and r"4K^2+(s-1)b^2" in eq[33]
assert "288T^5+1152T^4+3557T^3-1045T^2+3527T-63" in eq[41]
assert r"\deg G&1&4&2" in eq[42] and "132&14" in eq[44]
assert [int(i) for i in re.findall(r"\d{8,}", eq[42])] == [
    236744770464,
    1501525327392,
    5999589684576,
    18456015097805,
    5789894025778,
    17628715985249,
]
assert "9216j^9" in eq[51] and "253x^2+120x-16" in eq[62]
assert "216&216&217&217" in eq[65] and "902&714&915&725" in eq[65]
assert "52742&42745&52688&42712" in eq[66]
assert "2&2&0&1&2" in eq[67] and "2&2&1&3&3" in eq[67]
for s in tex, ja:
    assert all(n in s for n in ["21295", "4126", "270", "1,652", "1,269"])
assert head.splitlines() == [
    "Version: v3.160",
    "Publication date: 2026-12-28",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25656501",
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
    ("minimum160", "3e264e5f6c3319e7cef9d140e95cb3349c5daa67659bcdfa032bac2512dab889"),
    ("minimum159", "65072660161e351dc5ba08d379de0eeae26df64fae7c3c3dca13bbbe7f93f40e"),
    ("minimum158", "5442d987fb14e7b38cbbb27617cbdf457fa029e711719cefd29d7a135ef41023"),
    ("minimum153", "ec32c46f2fd4e5160729caca17c06cd07c2ffd2ee51a27f75bc2785cb33ddeee"),
]:
    assert sha256((root / "data" / (n + ".txt")).read_bytes()).hexdigest() == h
print(
    "68 matching displays, 805 Japanese lines, metadata, 3 references and 6 tables verified."
)


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 29
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25656501"
        assert [e[2] for e in pdf.get_toc()] == [2, 3, 5, 13, 19, 23, 27]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25656501",
            "https://doi.org/10.5281/zenodo.25656474",
            "https://doi.org/10.5281/zenodo.25633704",
            "https://doi.org/10.5281/zenodo.25656491",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "28 December 2026" in page
            and "v3.160" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("28 December 2026") for p in pages] == [2] + [1] * 28
        assert "".join(desc.split()) in "".join(pages[0].split())
        for i, word in [
            (2, "000002222222220"),
            (2, "000000223221222"),
            (4, "000002122320222"),
            (4, "000002232122220"),
            (12, "200002222232100"),
            (18, "111002001123123"),
            (22, "111002001233112"),
        ]:
            assert word in pages[i]
        raw = "\n".join(pages)
        assert raw.count("(") == raw.count(")") == 477
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(x.split()) for x in pages]
        assert "52742427455268842712" in dense[27]
        assert "902714915725" in dense[26]
        assert "236744770464" in dense[16] and "17628715985249" in dense[16]
        assert "13214" in dense[17] and "270" in dense[25]
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "--archive" in pages[-1]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 69))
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
pdf_name = "GST_v3.160_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
result = inspect(root / pdf_name)
print(
    "29 pages, 7 sections, 68 equation numbers, masks, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "28403b3068f17245e2a79ab64126a7466fc9edd58b171c53affef20a140530ff"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
