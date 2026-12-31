import limit
import argparse
from collections import Counter
import csv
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
assert len(eq) == 70 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert [re.findall(r"\\tag\{(\d+)\}", e) for e in eq] == [[str(i)] for i in range(1,71)]

assert re.findall(r"^## (.*)$",meta,re.M) == ["Title","Description","Keywords","References"]
head,title,desc,keywords,ref = re.split(r"\n\n## [^\n]+\n\n",meta.strip())
assert title in tex and keywords in tex
assert tex.split(r"\subhead{Abstract}",1)[1].split(r"\panel{",1)[0].strip()==desc
refs=ref.split("\n\n")
assert len(refs)==1 and ref in ja
assert ref.startswith("1. Okino, K. (2026). Generative Structural Theory v3.164 ")
body,doi=ref[3:].split(" DOI ")
assert doi=="10.5281/zenodo.25658295" and body+r" \bref{"+doi+"}" in tex
assert head=="Version: v3.165\nPublication date: 2026-12-28\nResource type: Preprint\nDOI: 10.5281/zenodo.25687252\nCreator: Okino, Koji\nAffiliation: SD Lab LLC\nORCID: 0009-0003-9273-9813"
assert re.findall(r"\\key\{Theorem (\d+)\.",tex)==[str(i) for i in range(1,7)]
assert len(re.findall(r"^\\sect\{",tex,re.M))==6
assert len(re.findall(r"^## [1-6]　",ja,re.M))==6
assert re.findall(r"^\*\*([^*]+)\*\*",ja,re.M)==["定理"+str(i) for i in range(1,7)]
assert len(ja.splitlines())==759 and "確定版　2026年12月28日" in ja
readme=(root/"README.md").read_text(encoding="utf8")
assert "GST_v3.165_distribution.zip" in readme
for word in ("10.5281/zenodo.25687252","0009-0003-9273-9813"):
    assert all(word in t for t in (meta,tex,ja))

# Generate the entries for the published incidence tables from the row file.
with (root/"results/choices165.tsv").open(encoding="ascii", newline="") as f:
    rows=list(csv.DictReader(f,delimiter="\t"))
assert len(rows)==len({(t["profile"],t["observed"]) for t in rows})==2016
def table(n):
    return [line.split("&") for raw in eq[n-1].splitlines()
            if (line:=raw.split(r"\\")[0]).startswith(tuple("0123456789&"))]
def summary(block):
    return [str(len({t["profile"] for t in block})),str(len(block))]+[
        str(sum(t["upper_bound"]==k for t in block)) for k in "12"]
assert table(4)==[[k]+summary([t for t in rows if t["heavy_count"]==k])
                  for k in "789"]+[[""]+summary(rows)]
labels = "1 2 3 4 5 12 13 14 15 23 24 25 34 35 45".split()
centers = Counter()
for t in rows:
    if t["heavy_count"]=="7":
        u = t["unobserved_heavy"]
        w = t["profile"][labels.index(u)]
        centers[w,t["light_count"],t["test"]]+=1
assert table(12)==[[w,l,str(a),str(b),str(a+b)]
                   for w,l in sorted({k[:2] for k in centers})
                   for a,b in [(centers[w,l,"kernel_excluded"],centers[w,l,"kernel_possible"])]]
for i in ("1","2"):
    n=sum(t["residual_degree_16"]==i for t in rows)
    assert i+"&"+str(n)+r"\text{ choices}" in eq[15]
assert sum(t["in_minimum163"]=="1" for t in rows)==392
for k,a in [(19,"2,1,6,8,4,6"),(20,"000001222222122}&12534&45,12"),
            (20,"000002221221222}&23451&45,14"),(22,"2,2,1&4,4,4&1,1,1&5&12"),
            (22,"2,2,2&3,4,4&1,2,2&6&11"),(37,"disjoint}&5&10&20"),
            (37,"adjacent}&6&14&7"),(68,"1,3,4,6,8,9,12"),
            (70,"196&20890&15066"),(70,"961&49644&40352")]:
    assert a in eq[k-1], (k,a)
demo=(root/"results/demo165.log").read_text(encoding="ascii")
for t,r in zip(("19","62"),demo.split("Case ")[1:]):
    assert "residue "+t+" modulo 107" in r
    values = re.findall(r"^(\d+) C (\d+) recovered",r,re.M)
    assert len(values)==7
    assert "split}&"+"&".join(a for a,b in values) in eq[68]
    assert "at }"+t+"&"+"&".join(b for a,b in values) in eq[68]
print("Tables (4), (12), (16) and (69) match the incidence file and reconstruction log.")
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
print("70 matching displays, 759 Japanese lines, metadata, 1 reference and 11 tables verified.")
def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 32
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25687252"
        assert [e[2] for e in pdf.get_toc()] == [2, 5, 14, 21, 25, 31]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25658295",
            "https://doi.org/10.5281/zenodo.25687252",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "28 December 2026" in page
            and "v3.165" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("28 December 2026") for p in pages] == [2] + [1] * 31
        assert "".join(desc.split()) in "".join(pages[0].split())
        assert "000001222222122" in pages[13] and "000002221221222" in pages[13]
        raw = "\n".join(pages)
        assert raw.count("(") == raw.count(")") == 260
        assert all(p.count("(") == p.count(")") for p in pages)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(x.split()) for x in pages]
        for page,n in ((3,4),(8,12)):
            literal="".join("".join(line) for line in table(n))
            assert literal+"("+str(n)+")" in dense[page-1]
        assert "0000012222221221253445,12adjacent0000022212212222345145,14" in dense[13]
        assert "disjoint51020adjacent6147(37)" in dense[19]
        assert "γat194428648861112γat6210338374362857(69)" in dense[30]
        assert "9614964440352" in dense[31] and "1962089015066" in dense[31]
        for k,i in enumerate((3,4,12,14,21,25),1):
            assert "Theorem"+str(k)+"." in dense[i-1]
        assert all(78 < b[0] and b[2] < 519 for p in pdf for b in p.get_text("blocks"))
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "--archive" in pages[-1]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 71))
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
pdf_name = "GST_v3.165_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
assert sha256((root / pdf_name).read_bytes()).hexdigest() in readme
result = inspect(root / pdf_name)
print(
    "32 pages, 6 sections, 70 equation numbers, profiles, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "e35e61f316915fd63256680e06789241d11c378a4c92c80971bd03da7d357897"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
