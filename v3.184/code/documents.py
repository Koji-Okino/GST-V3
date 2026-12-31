# The Japanese headings below are matched by Unicode code point.
"""Distribution checks, with optional comparison against fresh TeX builds."""

from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import argparse, csv, re
from collections import Counter
from hashlib import sha256
import pymupdf as fitz

base = Path(__file__).resolve().parents[1]


def read(name):
    return (base / name).read_text(encoding="utf8")


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def dense(s):
    return "".join(s.split())


def table(p):
    return list(csv.DictReader(read(p).splitlines(), delimiter="\t"))


tex = read("paper.tex")
ja = read("PROOF_ja.md")
meta = read("ZENODO.md")
readme = read("README.md")
assert re.findall(r"^## (.+)$", meta, re.M) == [
    "Title",
    "Description",
    "Keywords",
    "References",
]
head, title, desc, keys, bib = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
assert head == """Version: v3.184
Publication date: 2026-12-30
Resource type: Preprint
DOI: 10.5281/zenodo.25741540
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r"\subhead{Abstract}")[1].split(r"\subhead{Keywords}")[0].strip() == desc
refs = bib.splitlines()
assert len(refs)==7
dois=["10.5281/zenodo."+n for n in ("25741498","25716318","25721042")]
dois+=["10.1016/j.aim.2004.04.009","10.1090/S0002-9947-1989-0951883-8",
       "10.5281/zenodo.25716377","10.1134/S0016266320020057"]
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r.startswith(str(i)+". ") and r in ja and r.endswith(d)
    assert r[3:].rsplit(" DOI " if " DOI " in r else " https",1)[0] in tex
    assert (r"\bref{"+d+"}" if " DOI " in r else r"\href{https://doi.org/"+d+"}") in tex
    assert ("["+str(i)+",") in tex or ("["+str(i)+"]") in tex.split(r"\cont{References}")[0]
assert title in ja and "PREPRINT" in tex and "確定版" in ja
assert "10.5281/zenodo.25741540" in ja and "10.5281/zenodo.25741540" in readme
assert re.findall(r"^## (\d+)",ja,re.M)==list("123")
assert re.findall(r"\\key\{Theorem (\d+)\.",tex)==list("123")
assert re.findall(r"^\*\*\u5b9a\u7406(\d+)\*\*",ja,re.M)==list("123")
eq=re.findall(r"\\\[\n(.*?)\n\\\]",tex,re.S)
numbers=list(map(str,range(1,56)))
assert len(eq)==55 and eq==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
assert re.findall(r"\\tag\{(\d+)\}",tex)==numbers
assert all(line.count("$")%2==0 for line in ja.splitlines())
assert all("SD Lab LLC" in t for t in (tex,ja,meta,readme))
print("Three theorems, 55 numbered displays, seven references and metadata verified.")
data=table("results/five184.tsv")
assert len(data)==5166 and Counter(int(r['bound184']) for r in data)=={
    1:1135,2:404,4:2814,5:172,6:619,7:19,8:3}
assert len(table("results/seven184.tsv"))==22
outside=table("results/outside184.tsv")
assert len(outside)==13
changed=[r for r in outside if r["bound184"]=="6"]
assert [int(r['id']) for r in changed]==[17,18,20,26,27,28,34]
assert all("&".join([r["id"],r["profile"],r["observed"],r["central"]]) in eq[36] for r in changed)
profiles=[r["profile"] for r in table("data/boundary183.tsv") if r["n"]=="15"]
assert len(profiles)==4 and all(p in eq[-1] for p in profiles)
reallog=read("results/real184.log").splitlines()
assert reallog[5]=="Total 16000 3828 10972 1192 8"
for row in reallog[3:5]:
    assert row.replace(' ','&') in eq[-2]
assert re.sub(r'[^A-Z0-9]','',eq[48].split(r'\tag')[0])==dense(reallog[-1])
assert "Singular before minimum: 58" in read("results/moments184.log")
assert "Product matches: 222" in read("results/pairing184.log")
tri=read("results/triangle184.log").splitlines()
assert tri[-2] == reallog[6] and re.fullmatch(r"S3 multiset [0-9a-f]{64}",tri[-2])
assert tri[-1].endswith("First family 524, second family 15476.")
assert "444 equal rank increments" in read("results/moments184.log")
assert "Base orders and shifted controls: 197" in read("results/pairing184.log")
assert read("results/constant184.log").count("matches 139 moments")==2
assert "5137" in tex and "5144" in tex and "5,144" in ja
assert r"Y_+" in eq[42] and r"Y_+" in eq[44]
assert "Final distribution" in readme
print("Tables, profiles, orders and counts verified.")

def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==27
        assert [e[2] for e in pdf.get_toc()]==[2,18,23]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25741540"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==9
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25741540"]),
            "https://orcid.org/0009-0003-9273-9813"}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.184" in v and "PREPRINT" in v and
                   "30 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        for i,j in enumerate([2,18,23],1):
            assert "Theorem"+str(i)+"." in dense(pages[j-1])
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert all(p in pages[25] for p in profiles)
        assert all(r['profile'] in pages[17] for r in changed)
        assert "5144" in pages[21] and "10636" in pages[24]
        assert "python -B code/replay.py --full" in pages[25] and "python -B code/replay.py --full" in ja
        assert "Asecondproofofthedeterminant" in dense(pages[16])
        assert "5137" in pages[21] and "15380" in pages[25]
        assert "RESEARCH DRAFT" not in raw
        assert raw.count("(")==raw.count(")")==447
        assert all(v.count("(")==v.count(")") for v in pages)
        assert "\ufffd" not in raw and all(ord(c)>=32 or c=="\n" for c in raw)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$",raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text("blocks"))
        assert re.findall(r"^\((\d+)\)$",raw,re.M)==numbers
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest()
                      for d in (100,200)]) for p in pdf]

parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument("--strict",action="store_true")
parser.add_argument("builds",type=Path,nargs="*")
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error("--strict requires a fresh PDF build")
main=base/"GST_v3.184_EN.pdf"
rawhash="375dbae0bb5064bc7e323b0c0aa093e37c7c7cfbad87e0c519142c8b17544716"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="e28007cacaecee79df87e3106a3c0257fb860dc322924fdf60cb71f3ab5edd6d"
orig=inspect(main)
print("27 pages, 55 numbers, 447 parenthesis pairs, 9 links and replay command verified.")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 27 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash
        print("Original build hash verified.")
