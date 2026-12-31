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
assert len(eq) == 65 and eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert [re.findall(r"\\tag\{(\d+)\}", e) for e in eq] == [[str(i)] for i in range(1,66)]

assert re.findall(r"^## (.*)$",meta,re.M) == ["Title","Description","Keywords","References"]
head,title,desc,keywords,ref = re.split(r"\n\n## [^\n]+\n\n",meta.strip())
assert title in tex and keywords in tex
assert tex.split(r"\subhead{Abstract}",1)[1].split(r"\panel{",1)[0].strip()==desc
refs=ref.splitlines()
assert len(refs)==2 and ref in ja
for k, (entry, version, record) in enumerate(zip(refs, ("165","164"), ("25687252","25658295")),1):
    assert entry.startswith(f"{k}. Okino, K. (2026). Generative Structural Theory v3.{version} ")
    body,doi=entry[3:].split(" DOI ")
    assert doi=="10.5281/zenodo."+record and body+r" \bref{"+doi+"}" in tex
assert head=="Version: v3.166\nPublication date: 2026-12-28\nResource type: Preprint\nDOI: 10.5281/zenodo.25687292\nCreator: Okino, Koji\nAffiliation: SD Lab LLC\nORCID: 0009-0003-9273-9813"
assert re.findall(r"\\key\{Theorem (\d+)\.",tex)==[str(i) for i in range(1,7)]
assert len(re.findall(r"^\\sect\{",tex,re.M))==6
assert len(re.findall(r"^## [1-6]　",ja,re.M))==6
assert re.findall(r"^\*\*([^*]+)\*\*",ja,re.M)==["定理"+str(i) for i in range(1,7)]
assert len(ja.splitlines())==737 and "確定版　2026年12月28日" in ja
readme=(root/"README.md").read_text(encoding="utf8")
assert "GST_v3.166_distribution.zip" in readme
for word in ("10.5281/zenodo.25687292","0009-0003-9273-9813"):
    assert all(word in t for t in (meta,tex,ja))

def log(name):
    return (root / "results" / (name+".log")).read_text(encoding="utf8")


def choices(name):
    with (root / "results" / (name+".tsv")).open(encoding="ascii", newline="") as f:
        data = list(csv.DictReader(f,delimiter="\t"))
    by_key = {(r["profile"],r["observed"]):r for r in data}
    assert len(data)==len(by_key)==2016
    return by_key


assert sha256((root/"results/choices165.tsv").read_bytes()).hexdigest()==(
    "5066bd14c61358c417b1853db62329f1b16b4069477c3ede48f057d2f7334404"
)
before,now=choices("choices165"),choices("choices166")
assert list(before)==list(now)
profiles={k[0] for k in now}
assert len(profiles)==196
open_profiles={k[0] for k,r in now.items() if r["new_bound"]=="2"}
assert len(open_profiles)==36 and len(profiles-open_profiles)==160
assert all(sum(int(w)>=2 for w in profile)==7 for profile in open_profiles)
assert Counter(r["reason"] for r in now.values() if r["new_bound"]=="2")=={
    "all_negative_open":51,"eight_points_open":18}
labels = "1 2 3 4 5 12 13 14 15 23 24 25 34 35 45".split()
table,excluded,transition=Counter(),Counter(),Counter()
minimum=[]
for key,r in now.items():
    prev=before[key]
    assert r["old_bound"]==prev["upper_bound"]
    transition[r["old_bound"],r["new_bound"]]+=1
    if prev["in_minimum163"]=="1":
        assert r["new_bound"]=="1"
        minimum.append(key[0])
    if r["old_bound"]=="2":
        w=key[0][labels.index(prev["unobserved_heavy"])]
        group=(w,r["projected_points"],r["max_collinear"])
        table[group]+=1
        excluded[group]+=int(r["new_bound"]=="1")
assert len(minimum)==392 and len(set(minimum))==14
assert transition=={("1","1"):1782,("2","1"):165,("2","2"):69}
rows=["&".join((*k,str(table[k]),str(excluded[k]))) for k in table]
assert sorted(rows)==sorted(re.findall(r"^\d+(?:&\d+){4}",eq[4],re.M))
assert "1782+70+74+2+19=1947" in eq[18] and "2016-1947=18+51" in eq[18]
signs=Counter(r["negative_signs"] for r in now.values() if r["negative_signs"]!="-")
assert signs=={"0":2,"2":19,"3":51}
joint=log("joint166")
assert joint.count("H squarefree, pairwise gcd degrees 0 0 0, joint test 1")==2
for k,deg in (("D",10),("A",14)):
    assert joint.count(f"deg {deg} deg gcd(E,AX) 0 real 2")==3
    assert k+"}&"+",".join([str(deg)]*3)+"&0,0,0&0,0,0" in eq[45]
gap=log("gap166")
assert "Control at A=4 without the single-sign test: 6 0 0 4" in gap
assert "$A=4$ to $6,0,0,4$" in tex and "$A=4$ の行は $6,0,0,4$" in ja
totals=re.findall(r"^A (\d+) n (\d+) counts (\d+) (\d+) (\d+) (\d+)$",gap,re.M)
assert len(totals)==5 and all("&".join(row) in eq[62] for row in totals)
pairs=re.findall(r"^(I+) \(2, 1, 1, 1, 1\) \(([\d, ]+)\)$",gap,re.M)
assert len(pairs)==2
for label,row in pairs:
    assert label+"&"+row.replace(", ","&") in eq[63].replace("}","")
counts=log("counts")
assert "961 49644 40352" in counts and "(196, 20890, 15066)" in counts
assert "(2, 14, 14)" in counts and "14 minimum profiles" in counts
assert all(row in eq[64] for row in ("961&49644&40352","196&20890&15066","14&14&14"))
print("2016 old and new records, 392 minimum choices and displays (5), (19), (46), (63)-(65) verified.")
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
print("65 matching displays, 737 Japanese lines, metadata, 2 references and 11 data files verified.")


def inspect(path):
    with fitz.open(path) as pdf:
        assert (
            len(pdf) == 34
            and pdf.metadata["title"] == title
            and pdf.metadata["keywords"] == keywords
        )
        assert pdf.metadata["author"] == "Koji Okino"
        assert pdf.metadata["subject"] == "DOI 10.5281/zenodo.25687292"
        assert [e[2] for e in pdf.get_toc()] == [2, 12, 18, 23, 30, 33]
        assert {
            link["uri"] for p in pdf for link in p.get_links() if "uri" in link
        } == {
            "https://doi.org/10.5281/zenodo.25658295",
            "https://doi.org/10.5281/zenodo.25687252",
            "https://doi.org/10.5281/zenodo.25687292",
            "https://orcid.org/0009-0003-9273-9813",
        }
        pages = [p.get_text() for p in pdf]
        assert all(
            "PREPRINT" in page
            and "28 December 2026" in page
            and "v3.166" in page
            and "\ufffd" not in page
            and page.split()[-2:] == ["/", str(i)]
            for i, page in enumerate(pages, 1)
        )
        assert [p.count("28 December 2026") for p in pages] == [2] + [1] * 33
        assert "".join(desc.split()) in "".join(pages[0].split())
        assert "000001222222122" in pages[11] and "000002221221222" in pages[11]
        raw = "\n".join(pages)
        assert "7→" not in raw
        assert raw.count("(") == raw.count(")") == 313
        assert all(p.count("(") == p.count(")") for p in pages)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$", raw)
        dense = ["".join(x.split()) for x in pages]
        assert all(row.replace("&","") in dense[2] for row in rows)
        assert "D10,10,100,0,00,0,0A14,14,140,0,00,0,0(46)" in dense[21]
        assert "".join("".join(r) for r in totals)+"(63)" in dense[31]
        assert "I4444444444III4444544443(64)" in dense[31]
        assert "9614964440352" in dense[32] and "1962089015066" in dense[32]
        for k,i in enumerate((2,12,16,18,23,30),1):
            assert "Theorem"+str(k)+"." in dense[i-1]
        assert all(78 < b[0] and b[2] < 519 for p in pdf for b in p.get_text("blocks"))
        assert all("".join(r[3:].split()) in dense[-1] for r in refs)
        assert "--archive" in pages[-2]
        assert all(glyph in pages[19] for glyph in ("⌊","⌋","(41)"))
        assert "6,0,0,4" in dense[31]
        assert all(ord(c) >= 32 or c == "\n" for page in pages for c in page)
        assert re.findall(r"^\((\d+)\)$", "\n".join(pages), re.M) == list(
            map(str, range(1, 66))
        )
        assert [z.strip() for z in pages[-2].splitlines() if "replay.py" in z] == [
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
pdf_name = "GST_v3.166_EN.pdf"
assert sorted(p.name for p in root.rglob("*.pdf")) == [pdf_name]
assert sha256((root / pdf_name).read_bytes()).hexdigest() in readme
result = inspect(root / pdf_name)
print(
    "34 pages, 6 sections, 65 equation numbers, profiles, counts and replay command verified."
)
for f in args.builds:
    assert inspect(f) == result, "Text or page rendering differs: " + str(f)
    print("All text and RGB pixels match at 100 and 200 dpi.")
    if args.strict:
        expected = "07379a30b73e0899fa0bdbd0503af796914e2c14f396f539f6462f45ac721c02"
        assert (
            sha256(f.read_bytes()).hexdigest() == expected
        ), "TeX binary differs: " + str(f)
        print("Original two-pass TeX hash verified.")
