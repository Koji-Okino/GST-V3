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
assert len(eq) == 50 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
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
    zip(refs, ("160", "156"), ("25656501", "25633704")), 1
):
    assert entry.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{ver} "
    )
    body, doi = entry[3:].split(" DOI ")
    assert doi == "10.5281/zenodo." + pid
    assert body + r" \bref{" + doi + "}" in tex
assert re.findall(r"\\key\{Theorem (\d+)\.", tex) == ["1", "2", "3", "4", "5"]
assert len(re.findall(r"^\\sect\{", tex, re.M)) == 6
headers = re.findall(r"^\*\*([^*]+)\*\*", ja, re.M)
assert len(headers) == 5 and [s[-1] for s in headers] == ["1", "2", "3", "4", "5"]
assert len(set(s[:-1] for s in headers)) == 1
assert "0009-0003-9273-9813" in ja and "2026" in ja
assert all("10.5281/zenodo.25656511" in z for z in [tex, ja, meta])
assert len(re.findall(r"^## [1-6]", ja, re.M)) == 6
assert (
    "\u78ba\u5b9a\u7248\u30002026\u5e7412\u670828\u65e5" in ja
    and len(ja.splitlines()) == 742
)
assert all(
    w in eq[7] for w in ("200002222021212", "200002222032102", "200002222221210")
)
assert r"F_2-F_3&=Hacdq" in eq[4] and "Iabpq" in eq[4]
assert r"n\lambda R^2-moG^2=HIq^2" in eq[6]
assert "169w^4-428w^3+442w^2-216w+41" in eq[22]
assert r"64&16" in eq[25] and r"0&0&32&32&16&16" in eq[42]
assert "2+15&4+30" in eq[45] and "2443&1841&2447&1844" in eq[47]
assert "50299&40904&50241&40868" in eq[48] and "2&2&1&1&2" in eq[49]
for s in (tex, ja):
    assert all(
        n in s for n in ["391680", "136", "638", "1009", "770", "610", "262", "205"]
    )
coeffs = [int(n) for n in (root / "data/trace161.txt").read_text().split()]
zpoly = eq[40].replace("\\\\", "").replace("&", "").replace("\n", "").replace(" ", "")
assert (
    "".join(
        ("+" if i and n > 0 else "")
        + str(n)
        + (
            "z^{" + str(17 - i) + "}"
            if i < 8
            else "z^" + str(17 - i) if i < 16 else "z" if i == 16 else ""
        )
        for i, n in enumerate(coeffs)
    )
    in zpoly
)
assert "149 masks in 134 orbits" in tex and "Exactly 30 orders" in tex
assert "149" in ja and "134" in ja and "120" in ja
assert head.splitlines() == [
    "Version: v3.161",
    "Publication date: 2026-12-28",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25656511",
    "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813",
]
for n, h in [
    ("frames161", "236b9fb7727b95bc5c648f851616e5e4e46f040f8b826d2aa922fd37fffcf103"),
    ("trace161", "73ac237988e1f7a4be18dd5ef7158e608253280791b29d2ed18d49e58e58ce0a"),
    ("minimum161", "cd3df3bedfc22a230cda85ffaffb3ab1b13d93bda0e8ed4ee7bee546b55942ef"),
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
    "50 matching displays, 742 Japanese lines, metadata, 2 references and 9 tables verified."
)


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 21
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25656511"
        assert [e[2] for e in pdf.get_toc()] == [2, 3, 6, 11, 17, 19]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25656511",
            "https://doi.org/10.5281/zenodo.25656501",
            "https://doi.org/10.5281/zenodo.25633704",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "28 December 2026" in page
            and "v3.161" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("28 December 2026") for p in pages] == [2] + [1] * 20
        assert "".join(desc.split()) in "".join(pages[0].split())
        for i, word in [
            (4, "200002222021212"),
            (4, "200002222032102"),
            (4, "200002222221210"),
            (10, "210001222011222"),
        ]:
            assert word in pages[i]
        raw = "\n".join(pages)
        assert raw.count("(") == raw.count(")") == 261
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(x.split()) for x in pages]
        assert "50299409045024140868" in dense[19]
        assert "2443184124471844" in dense[18]
        assert "149masksin134orbits" in dense[18] and "Exactly30orders" in dense[18]
        assert "391680" in dense[17] and "638" in dense[15]
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "--archive" in pages[-1]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 51))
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
pdf_name = "GST_v3.161_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
result = inspect(root / pdf_name)
print(
    "21 pages, 6 sections, 50 equation numbers, masks, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "39448b0cc02267c00e2b7bd48194e67c77fda526af9bd303370d0d426ca63ddf"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
