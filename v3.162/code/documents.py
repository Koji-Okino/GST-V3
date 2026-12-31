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
assert len(eq) == 54 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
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
    zip(refs, ("161", "159", "160"), ("25656511", "25656491", "25656501")), 1
):
    assert entry.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{ver} "
    )
    body, doi = entry[3:].split(" DOI ")
    assert doi == "10.5281/zenodo." + pid
    assert body + r" \bref{" + doi + "}" in tex
assert re.findall(r"\\key\{Theorem (\d+)\.", tex) == ["1", "2", "3", "4", "5", "6"]
assert len(re.findall(r"^\\sect\{", tex, re.M)) == 6
headers = re.findall(r"^\*\*([^*]+)\*\*", ja, re.M)
assert len(headers) == 6 and [s[-1] for s in headers] == ["1", "2", "3", "4", "5", "6"]
assert len(set(s[:-1] for s in headers)) == 1
assert "0009-0003-9273-9813" in ja and "2026" in ja

assert all("10.5281/zenodo.25656528" in z for z in [tex, ja, meta])
assert len(re.findall(r"^## [1-6]", ja, re.M)) == 6
assert "\u78ba\u5b9a\u7248\u30002026\u5e7412\u670828\u65e5" in ja and len(ja.splitlines()) == 725
assert all(
    f"Section {n}" in tex or f"Sections {n}" in tex or n == 4 for n in range(2, 7)
)
for word in [
    "000002232210222",
    "000002322212022",
    "000003222222120",
    "211001122001223",
]:
    assert all(word in z for z in [tex, ja])
for n, part in [
    (3, "1,12,13,23,24,25"),
    (5, "a1a0"),
    (8, "n/2"),
    (9, "1b1a"),
    (10, "W_iN_jN_k"),
    (18, "-3r^2+3"),
    (19, "(m-n-Z)"),
    (21, "3y+z"),
    (23, "3p-53/9"),
    (24, "p-3q"),
    (25, "175/16"),
    (26, "(2,0,1)"),
    (30, r"U\mid P-NK"),
    (32, "2301&1759"),
    (33, "(r+1)^3"),
    (34, "9r^3-77r^2"),
    (35, "256a^5p"),
    (36, "27k^2+26k+27"),
    (41, "(t-kx)^2"),
    (48, "k^{174}(k-1)^{111}"),
    (50, "29140373"),
    (51, r"2^{\min(r,16)}"),
    (52, "19&224&126&32&20"),
    (53, "387&301&388&302"),
    (54, "49912&40603&49853&40566"),
]:
    assert part in eq[n - 1], n
for s in (tex, ja):
    assert all(
        w in s for w in ["7872", "24896", "24416", "1224", "3525120", "742", "582"]
    )
assert "18k^9-32k^8+4103k^7-3236k^6+2895k^5-2580k^4+717k^3-620k^2+59k-44" in eq[
    47
].replace("\\\\", "").replace("&", "").replace("\n", "").replace(" ", "")
assert head.splitlines() == [
    "Version: v3.162",
    "Publication date: 2026-12-28",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25656528",
    "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813",
]
for n, h in [
    ("minimum162", "037e57b45f8513dffeb2695271973bbbb26241cf1bca73d37a0a037d3b7b1756"),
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
    "54 matching displays, 725 Japanese lines, metadata, 3 references and 10 tables verified."
)


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 25
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25656528"
        assert [e[2] for e in pdf.get_toc()] == [2, 3, 6, 13, 18, 23]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25656511",
            "https://doi.org/10.5281/zenodo.25656501",
            "https://doi.org/10.5281/zenodo.25656491",
            "https://doi.org/10.5281/zenodo.25656528",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "28 December 2026" in page
            and "v3.162" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("28 December 2026") for p in pages] == [2] + [1] * 24
        assert "".join(desc.split()) in "".join(pages[0].split())
        for i, word in [
            (5, "000003222222120"),
            (9, "000002232210222"),
            (12, "000002322212022"),
            (17, "211001122001223"),
        ]:
            assert word in pages[i]
        raw = "\n".join(pages)
        assert raw.count("(") == raw.count(")") == 379
        assert all(p.count("(") == p.count(")") for p in pages)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(x.split()) for x in pages]
        assert "49912406034985340566" in dense[23]
        assert "387301388302" in dense[22]
        assert "3525120" in dense[21] and "1224" in dense[21]
        assert "7872" in dense[2] and "24896" in dense[3]
        assert all(78 < b[0] and b[2] < 519 for p in pdf for b in p.get_text("blocks"))
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "--archive" in pages[-1]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 55))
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
pdf_name = "GST_v3.162_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
result = inspect(root / pdf_name)
print(
    "25 pages, 6 sections, 54 equation numbers, masks, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "50eec68f065278182e56ef05efab27023e2969ec8cef2373e0b3d64f09d800af"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
