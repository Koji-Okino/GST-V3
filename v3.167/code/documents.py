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
assert len(eq) == 83 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert [re.findall(r"\\tag\{(\d+)\}", e) for e in eq] == [[str(i)] for i in range(1,84)]

assert re.findall(r"^## (.*)$",meta,re.M) == ["Title","Description","Keywords","References"]
head,title,desc,keywords,ref = re.split(r"\n\n## [^\n]+\n\n",meta.strip())
assert title in tex and keywords in tex
assert tex.split(r"\subhead{Abstract}",1)[1].split(r"\subhead{Keywords}",1)[0].strip()==desc
refs=ref.splitlines()
assert len(refs)==2 and ref in ja
for k, (entry, version, record) in enumerate(zip(refs, ("166","165"), ("25687292","25687252")),1):
    assert entry.startswith(f"{k}. Okino, K. (2026). Generative Structural Theory v3.{version} ")
    body,doi=entry[3:].split(" DOI ")
    assert doi=="10.5281/zenodo."+record and body+r" \bref{"+doi+"}" in tex
assert head=="Version: v3.167\nPublication date: 2026-12-28\nResource type: Preprint\nDOI: 10.5281/zenodo.25687317\nCreator: Okino, Koji\nAffiliation: SD Lab LLC\nORCID: 0009-0003-9273-9813"
assert re.findall(r"\\key\{Theorem (\d+)\.",tex)==[str(i) for i in range(1,6)]
assert len(re.findall(r"^\\sect\{",tex,re.M))==6
assert len(re.findall(r"^## [1-6]　",ja,re.M))==6
assert re.findall(r"^\*\*([^*]+)\*\*",ja,re.M)==["定理"+str(i) for i in range(1,6)]
assert len(ja.splitlines())==868 and "確定版　2026年12月28日" in ja
assert "Write $x$ for the variable of each univariate gcd." in tex
assert "$x$ is $a$ or $b$, and in each exceptional pencil it is $a$." in tex
assert "一般族では $x$ は $a$ または $b$、各例外鉛筆では $a$ である。" in ja
readme=(root/"README.md").read_text(encoding="utf8")
assert "GST_v3.167_distribution.zip" in readme
for word in ("10.5281/zenodo.25687317","0009-0003-9273-9813"):
    assert all(word in t for t in (meta,tex,ja))


def log(name):
    return (root / "results" / (name+".log")).read_text(encoding="utf8")

def records(k):
    path = root/"results"/("choices"+str(k)+".tsv")
    with path.open(encoding="ascii",newline="") as stream:
        rows=list(csv.DictReader(stream,delimiter="\t"))
    data={(r["profile"],r["observed"]):r for r in rows}
    assert len(data)==len(rows)==2016
    return data

early,old,now=map(records,(165,166,167))
assert early.keys()==old.keys()==now.keys()
assert sum(int(r["in_minimum163"]) for r in early.values())==392
for key,r in now.items():
    assert early[key]["upper_bound"]==old[key]["old_bound"]
    assert r["old_bound"]==old[key]["new_bound"]
    assert r["new_bound"]==("2" if r["reason"]=="eight_points_open" else "1")
    if early[key]["in_minimum163"]=="1":
        assert r["new_bound"]=="1"
assert Counter((r["old_bound"],r["new_bound"])for r in now.values())=={
    ("1","1"):1947,("2","1"):51,("2","2"):18}
assert len({p for p,o in now})==196
assert len({p for (p,o),r in now.items() if r["new_bound"]=="2"})==18
def table(k):
    return "".join(eq[k-1].split())
for line in log("typeI167").splitlines():
    if not line[0].isdigit():
        continue
    a=line.split()
    val={"full":r"\text{rank}","ratio":r"\text{ratio}","matrix":r"\text{matrix}"}.get(a[4],a[-1])
    assert "&".join(a[:4]+[val]) in table(27)
for n,values in {
    13:["12,13,14,15","12,12,13,13"],
    38:["&4&s(s-1)^5","&2&s(s-\\sigma_\\pm)","&10&s"],
    42:["&5&5&2","&3&3&2","&6&4&3","&4&4&1","&18&16&8"],
    48:["0&13&20","1&20&31","&33&51"],
    59:["&7&11&15","&15&15&3","&12&20&1","&14&18&1"],
    60:["7&168&1176&1158&18","8&27&756&756&0","9&1&84&84&0","&196&2016&1998&18"],
    71:["000001222222122","000002221221222"],
    83:["961&49644&40352","196&20890&15066","939&49579&40310","188&20852&15050"]
}.items():
    assert all(u in table(n) for u in values),n
assert "product of squares modulo 97 = 86" in log("compact167")
assert "14 minimum profiles" in log("counts")
print("2016 rows in each table, 392 minimum choices and numerical tables verified.")
assert sha256((root / "results/choices165.tsv").read_bytes()).hexdigest()=="5066bd14c61358c417b1853db62329f1b16b4069477c3ede48f057d2f7334404"
assert sha256((root / "results/choices166.tsv").read_bytes()).hexdigest()=="546f806fb280d2ae12b2a8150c81e93e1ae5193a27b60406e403696890603930"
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
print("83 matching displays, 868 Japanese lines, metadata, 2 references and 11 data files verified.")


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 34
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25687317"
        assert [e[2] for e in pdf.get_toc()] == [2, 7, 18, 24, 29, 34]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25687292",
            "https://doi.org/10.5281/zenodo.25687252",
            "https://doi.org/10.5281/zenodo.25687317",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "28 December 2026" in page
            and "v3.167" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("28 December 2026") for p in pages] == [2] + [1] * 33
        assert "".join(desc.split()) in "".join(pages[0].split())
        assert "000001222222122" in pages[28] and "000002221221222" in pages[28]
        raw = "\n".join(pages)
        assert "Write x for the variable of each univariate gcd." in " ".join(pages[22].split())
        assert "7→" not in raw
        assert raw.count("(") == raw.count(")") == 304
        assert all(p.count("(") == p.count(")") for p in pages)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(x.split()) for x in pages]
        for k,i in enumerate((2,7,18,24,29),1):
            assert "Theorem"+str(k)+"." in dense[i-1]
        assert all(78 < b[0] and b[2] < 519 for p in pdf for b in p.get_text("blocks"))
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "1962016199818" in dense[23] and "9614964440352" in dense[-1]
        assert all(d in dense[11] for d in ("2070","1260","1232","116","2838"))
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
pdf_name = "GST_v3.167_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
assert sha256((root / pdf_name).read_bytes()).hexdigest() in readme
result = inspect(root / pdf_name)
print(
    "34 pages, 6 sections, 83 equation numbers, profiles, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "51f4d2be11f669a2183752f5d6d8e5d9dff7a6da6fbbfcdcad453eeff6821165"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
