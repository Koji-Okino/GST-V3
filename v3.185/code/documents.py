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
assert head == """Version: v3.185
Publication date: 2026-12-30
Resource type: Preprint
DOI: 10.5281/zenodo.25741573
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r"\subhead{Abstract}")[1].split(r"\subhead{Keywords}")[0].strip() == desc
refs = bib.splitlines()
assert len(refs)==2
dois=["10.5281/zenodo.25741540","10.5281/zenodo.25741498"]
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r.startswith(str(i)+". ") and r in ja and r.endswith(d)
    assert r[3:].rsplit(" DOI " if " DOI " in r else " https",1)[0] in tex
    assert (r"\bref{"+d+"}" if " DOI " in r else r"\href{https://doi.org/"+d+"}") in tex
    assert ("["+str(i)+",") in tex or ("["+str(i)+"]") in tex.split(r"\cont{References}")[0]
assert title in ja and "PREPRINT" in tex and "確定版" in ja
assert "10.5281/zenodo.25741573" in ja and "10.5281/zenodo.25741573" in readme
assert re.findall(r"^## (\d+)",ja,re.M)==list("123")
assert re.findall(r"\\key\{Theorem (\d+)\.",tex)==list("123")
assert re.findall(r"^\*\*\u5b9a\u7406(\d+)\*\*",ja,re.M)==list("123")
eq=re.findall(r"\\\[\n(.*?)\n\\\]",tex,re.S)
numbers=list(map(str,range(1,64)))
assert len(eq)==63 and eq==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
assert re.findall(r"\\tag\{(\d+)\}",tex)==numbers
assert r"(m-h-i\kappa)\ne0" in eq[10]
assert r"a(m-h)=ib" in tex and r"a(m-h)=ib" in ja
assert "RESEARCH DRAFT" not in tex and "研究初稿" not in ja
assert "193 cases" in tex and "193例" in ja
assert len(ja.splitlines()) == 747
assert all(line.count("$")%2==0 for line in ja.splitlines())
assert all("SD Lab LLC" in t for t in (tex,ja,meta,readme))

print("Three theorems, 63 numbered displays, two references and metadata verified.")
data=table("results/five185.tsv")
assert len(data)==5166 and Counter(int(r['bound185']) for r in data)=={
    1:1135,2:404,4:2814,5:172,6:625,7:13,8:3}
assert len(table("results/seven185.tsv"))==16
assert sum(int(r["bound185"])<=6 for r in data)==5150
changed=[r for r in data if r['bound185']!=r['bound184']]
assert sorted(int(r["id178"]) for r in changed)==[19,21,22,23,24,25]
assert all("&".join([r['id178'],r["profile"],r["observed"]]) in eq[41] for r in changed)
profiles=[r["profile"] for r in table("data/gap184.tsv") if r["E"]=="6"]
assert len(profiles)==4 and all(p in tex and p in ja for p in profiles)
assert len(table("results/boundary185.tsv"))==91
assert len(table("results/gap185.tsv"))==441
for script, patterns in {
   'moments185':['222 137','58 22'],
   'direct185':['53 pairs: 27','45 8','only): 224'],
   'upper185':['24 leading','125 vanishing differences: 59','-11709154050048/48828125',
               '125/6','466807','98860 103392 0','202252'],
   'alternate185':['Rechecked minima: 53','Further minima: 31 total minima: 84','2=61 3=15 4=5 5=2 6=1'],
   'weight185':['222 137','58 22','0 then 1 for all 359'],
   'starframe185':['213','541','1296','168 Both: 472 Imaginary only: 656 Neither: 0'],
   'crt185':['Four primitive','310, 311','245 with all factors'],
   'bridge185':['342714','32354'],
   'residues185':['Removed four','441 rows','91 rows'],
   'star185':['1296','640','656','Remaining: 0'],
   'paired185':['310 311','245','K agrees'],
   'interpolate185':['469','310 311','245']}.items():
    assert all(k in read('results/'+script+'.log') for k in patterns)
alt=[tuple(map(int,line.split())) for line in read('results/alternate185.log').splitlines()
     if line and line[0].isdigit()]
assert len(alt)==len({row[:3] for row in alt})==84 and len({row[:2] for row in alt})==44
assert all(row[-2:]==(0,1) for row in alt)
assert "5150" in tex and "5,150" in ja
assert "Final distribution" in readme
print("Tables, profiles, numerical checks and counts verified.")

def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==29
        assert [e[2] for e in pdf.get_toc()]==[2,13,21]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25741573"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==4
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25741573"]),
            "https://orcid.org/0009-0003-9273-9813"}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.185" in v and "PREPRINT" in v and
                   "30 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        for i,j in enumerate([2,13,21],1):
            assert "Theorem"+str(i)+"." in dense(pages[j-1])
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert all(p in raw for p in profiles)
        assert all(r["profile"] in pages[20] for r in changed)
        assert "5150" in pages[27] and "441" in pages[19]
        assert "python -B code/replay.py --full" in pages[28] and "python -B code/replay.py --full" in ja
        assert "RESEARCH DRAFT" not in raw and "zero factor" in pages[4]
        assert "−3/5" in dense(pages[4]) and "84minima" in dense(pages[11])
        assert "466807" in pages[28] and "103392" in pages[28]
        assert raw.count("(")==raw.count(")")==468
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
main=base/"GST_v3.185_EN.pdf"
rawhash="3196e9100715efc635b09360fea2b26a1eda2ddf70485fb330869f0d58072a15"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="5d5c0325170f83329bb034c2a7ae759d47fb88a48f4ef53fbc1451e6a4394059"
orig=inspect(main)
print("29 pages, 63 numbers, 468 parenthesis pairs, 4 links and replay command verified.")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 29 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash
        print("Original build hash verified.")
