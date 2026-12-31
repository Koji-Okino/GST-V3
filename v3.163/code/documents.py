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
assert len(eq) == 83 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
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
    zip(refs, ("162", "159", "161"), ("25656528", "25656491", "25656511")), 1
):
    assert entry.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{ver} "
    )
    body, doi = entry[3:].split(" DOI ")
    assert doi == "10.5281/zenodo." + pid
    assert body + r" \bref{" + doi + "}" in tex
assert head == """Version: v3.163
Publication date: 2026-12-28
Resource type: Preprint
DOI: 10.5281/zenodo.25658278
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert re.findall(r"\\key\{Theorem (\d+)\.", tex) == list("12345")
assert tex.count(r"\key{Corollary.}") == 1
assert len(re.findall(r"^\\sect\{", tex, re.M)) == 6
assert len(re.findall(r"^## [1-6]\u3000", ja, re.M)) == 6
assert re.findall(r"^\*\*([^*]+)\*\*", ja, re.M) == [
    "\u5b9a\u7406" + str(i) for i in range(1, 6)
] + ["\u7cfb"]
assert len(ja.splitlines()) == 1000 and "\u78ba\u5b9a\u7248\u30002026\u5e7412\u670828\u65e5" in ja
assert all(
    w in s
    for s in (ja, tex, meta)
    for w in ["0009-0003-9273-9813", "10.5281/zenodo.25658278", "5184"]
)
for word in (
    "000002223221220",
    "110002011322221",
    "000001222222122",
    "000002221221222",
):
    assert word in tex and word in ja
for i, q in [
    (20, "T+HR"),
    (21, "4st"),
    (43, "P-NK"),
    (46, "3431&3122"),
    (49, "112"),
    (53, "5041"),
    (68, "106421820"),
    (73, "1,1,18,34"),
    (79, "W(D_3)"),
    (81, "961&49644&40352"),
    (82, "40310"),
]:
    assert q in eq[i - 1]
readme = (root / "README.md").read_text(encoding="utf8")
assert "GST_v3.163_distribution.zip" in readme
assert "GST_v3.163_EN.pdf" in readme
assert "確定版" in ja
for fragment in (
    "2H+U+V", "H-U+2V", "2H-2U+V", "af-b^2",
    "(l+1)^2", "(l-1/2)^2", "(3r-1)l^2+r-3=0",
    "(2k+33r^2-4r+21)^2", "(l+r^2-r+1)^2",
):
    assert fragment in tex and fragment in ja
assert all(not re.search(r"\([mrcioz]\d+\)", v) for v in [ja, tex])
for n, h in [
    (
        "allocations152",
        "7e8b1a3e25d50be17c08e79bd913d04e298fca09031f3f1efe3e030de1e33867",
    ),
    ("frames161", "236b9fb7727b95bc5c648f851616e5e4e46f040f8b826d2aa922fd37fffcf103"),
    ("minimum153", "ec32c46f2fd4e5160729caca17c06cd07c2ffd2ee51a27f75bc2785cb33ddeee"),
    ("minimum158", "5442d987fb14e7b38cbbb27617cbdf457fa029e711719cefd29d7a135ef41023"),
    ("minimum159", "65072660161e351dc5ba08d379de0eeae26df64fae7c3c3dca13bbbe7f93f40e"),
    ("minimum160", "3e264e5f6c3319e7cef9d140e95cb3349c5daa67659bcdfa032bac2512dab889"),
    ("minimum161", "cd3df3bedfc22a230cda85ffaffb3ab1b13d93bda0e8ed4ee7bee546b55942ef"),
    ("minimum162", "037e57b45f8513dffeb2695271973bbbb26241cf1bca73d37a0a037d3b7b1756"),
    ("minimum163", "ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e"),
    ("pencils152", "38033fbb62b0b2e0d419efdc98e798f1916a9999b42b03862c3305f51f72e7d7"),
    ("trace161", "73ac237988e1f7a4be18dd5ef7158e608253280791b29d2ed18d49e58e58ce0a"),
]:
    assert sha256((root / "data" / (n + ".txt")).read_bytes()).hexdigest() == h
print(
    "83 matching displays, 1000 Japanese lines, metadata, 3 references and 11 tables verified."
)


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 40
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25658278"
        assert [e[2] for e in pdf.get_toc()] == [2, 3, 11, 28, 35, 38]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25656511",
            "https://doi.org/10.5281/zenodo.25656528",
            "https://doi.org/10.5281/zenodo.25656491",
            "https://doi.org/10.5281/zenodo.25658278",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "28 December 2026" in page
            and "v3.163" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("28 December 2026") for p in pages] == [2] + [1] * 39
        assert "".join(desc.split()) in "".join(pages[0].split())
        assert "000002223221220" in pages[10]
        assert "110002011322221" in pages[27]
        raw = "\n".join(pages)
        assert raw.count("(") == raw.count(")") == 590
        assert all(p.count("(") == p.count(")") for p in pages)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(x.split()) for x in pages]
        assert "9614964440352" in dense[37] and "9394957940310" in dense[37]
        assert "49644403524957940310" in dense[38]
        assert "5184" in dense[36] and "1728" in dense[35]
        assert "7872" in dense[3] and "410" in dense[3]
        assert all(78 < b[0] and b[2] < 519 for p in pdf for b in p.get_text("blocks"))
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "--archive" in pages[-1]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 84))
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
pdf_name = "GST_v3.163_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
assert sha256((root / pdf_name).read_bytes()).hexdigest() in readme
result = inspect(root / pdf_name)
print(
    "40 pages, 6 sections, 83 equation numbers, masks, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "6de9ccc6f0bae6f55a75e612e8f1f13c67ee973305beb55a36628fd999f8275a"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
