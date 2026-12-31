import limit
import argparse
from itertools import permutations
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
assert len(eq) == 78 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert [re.findall(r"\\tag\{(\d+)\}", e) for e in eq] == [[str(i)] for i in range(1,79)]

# Agreement of the two source languages alone cannot detect a shared omission.
# Read the actual table and test it against the inputs of both cut calculations.
rows53 = re.findall(r"^([1-5])&([\d,]+)&(\d+)(?:\\\\)?$", eq[52], re.M)
assert [(int(i), int(n)) for i, _, n in rows53] == list(
    enumerate([30, 20, 30, 20, 20], 1)
), "Unexpected row numbers or orbit sizes in (53)"
representatives = [row.replace(",", " ") for _, row, _ in rows53]
for script in ("robust164.py", "weights164.py"):
    source = (root / "code" / script).read_text(encoding="utf8")
    literals = re.findall(r'^\s*"([1-5 ]+)",\s*$', source, re.M)
    assert literals[-5:] == representatives, f"Table (53) disagrees with {script}"

labels = set("12345") | {a + b for a in "12345" for b in "12345" if a < b}
maximal = set()
for i, row, n in rows53:
    members = row.split(",")
    assert set(members) <= labels and len(members) == len(set(members))
    orbit = set()
    for perm in permutations("12345"):
        rename = dict(zip("12345", perm))
        orbit.add(frozenset("".join(sorted(rename[a] for a in s)) for s in members))
    assert len(orbit) == int(n), f"Table (53), row {i}: wrong orbit size"
    maximal.update(orbit)
assert len(maximal) == 120 and not any(a < b for a in maximal for b in maximal)
assert labels - set(rows53[-1][1].split(",")) == {"1", "2", "3", "4", "25", "35", "45"}
print("Table (53): five rows agree with both scripts, orbit sizes 30 20 30 20 20, 120 incomparable sets.")

assert re.findall(r"^## (.*)$",meta,re.M) == ["Title","Description","Keywords","References"]
head,title,desc,keywords,ref = re.split(r"\n\n## [^\n]+\n\n",meta.strip())
assert title in tex and keywords in tex
assert tex.split(r"\subhead{Abstract}",1)[1].split(r"\panel{",1)[0].strip()==desc
refs=ref.split("\n\n")
assert len(refs)==2 and ref in ja
for i,(entry,version,pid) in enumerate(zip(refs,("163","162"),("25658278","25656528")),1):
    assert entry.startswith(f"{i}. Okino, K. (2026). Generative Structural Theory v3.{version} ")
    body,doi=entry[3:].split(" DOI ")
    assert doi=="10.5281/zenodo."+pid
    assert body+r" \bref{"+doi+"}" in tex
assert head=='Version: v3.164\nPublication date: 2026-12-28\nResource type: Preprint\nDOI: 10.5281/zenodo.25658295\nCreator: Okino, Koji\nAffiliation: SD Lab LLC\nORCID: 0009-0003-9273-9813'
assert re.findall(r"\\key\{Theorem (\d+)\.",tex)==[str(i) for i in range(1,11)]
assert tex.count(r"\key{Corollary.}")==2
assert len(re.findall(r"^\\sect\{",tex,re.M))==7
assert len(re.findall(r"^## [1-7]　",ja,re.M))==7
assert re.findall(r"^\*\*([^*]+)\*\*",ja,re.M)==[
    "定理1","定理2","定理3","系","定理4","定理5","定理6","系","定理7","定理8","定理9","定理10"]
assert len(ja.splitlines())==896 and "確定版　2026年12月28日" in ja
readme=(root/"README.md").read_text(encoding="utf8")
assert "GST_v3.164_distribution.zip" in readme
for word in ("10.5281/zenodo.25658295","0009-0003-9273-9813"):
    assert all(word in t for t in (meta,tex,ja))
for k,a in [(6,"000001222222122"),(6,"000002221221222"),(33,"196&420"),
            (42,"221000012021223"),(49,"24,25,34,35&15&2&1"),
            (58,"10q+9&30"),(67,"15&5"),(74,"4RSE(S-R)"),
            (77,"196&20890&15066"),(77,"961&49644&40352&939&49579&40310")]:
    assert a in eq[k-1]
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
print("78 matching displays, 896 Japanese lines, metadata, 2 references and 11 tables verified.")
def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 34
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25658295"
        assert [e[2] for e in pdf.get_toc()] == [2, 4, 8, 12, 19, 22, 28]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25658278",
            "https://doi.org/10.5281/zenodo.25656528",
            "https://doi.org/10.5281/zenodo.25658295",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "28 December 2026" in page
            and "v3.164" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("28 December 2026") for p in pages] == [2] + [1] * 33
        assert "".join(desc.split()) in "".join(pages[0].split())
        assert "000001222222122" in pages[3] and "000002221221222" in pages[3]
        raw = "\n".join(pages)
        assert raw.count("(") == raw.count(")") == 342
        assert all(p.count("(") == p.count(")") for p in pages)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(x.split()) for x in pages]
        printed = re.findall(r"^([1-5])\n([0-9, ]+)\n(20|30)$", pages[21], re.M)
        assert [(i, s.replace(" ", ""), n) for i, s, n in printed] == rows53, (
            "The printed rows on page 22 differ from table (53)"
        )
        assert "96149644403529394957940310" in dense[32]
        assert "19620890150661882085215050" in dense[32]
        assert "165922196420" in dense[11]
        assert "Theorem10." in dense[28]
        assert all(78 < b[0] and b[2] < 519 for p in pdf for b in p.get_text("blocks"))
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "--archive" in pages[-1]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 79))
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
pdf_name = "GST_v3.164_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
assert sha256((root / pdf_name).read_bytes()).hexdigest() in readme
result = inspect(root / pdf_name)
print(
    "34 pages, 7 sections, 78 equation numbers, profiles, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "a8555986a18ec670d3f8949a9c87968bdd4f0e0b6186b38a0c7ce342935d26cf"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
