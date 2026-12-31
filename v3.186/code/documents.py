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
assert head == """Version: v3.186
Publication date: 2026-12-30
Resource type: Preprint
DOI: 10.5281/zenodo.25757693
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r"\subhead{Abstract}")[1].split(r"\subhead{Keywords}")[0].strip() == desc
refs = bib.splitlines()
dois=["10.5281/zenodo."+n for n in ["25741573","25741540","25741498"]]
assert len(refs)==3
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith(d)
    assert r in ja and r[3:].rsplit(' DOI ',1)[0] in tex
    assert r"\bref{"+d+"}" in tex and f"[{i}," in tex
assert title in ja and "PREPRINT" in tex and "確定版" in ja
assert "Final distribution" in readme and "RESEARCH DRAFT" not in tex
# Check unnumbered mathematics and prose separately from the 59 numbered displays.
for source in (tex, ja):
    assert '1/15-1/5=-2/15' in dense(source) and '-2/25' not in source
    assert r'(-1,1/3,-6/5,2/5)' in source
    assert r"p_5\le-35/2<-1" in source and r"p_5=-16" not in source
    assert r'-18\ge(p_5-2)+2-1/2' in source
    assert r'a_0+b_0+c_*=1' in source and r'3m\lambda v^2=0' in source
    assert r'G=x^3+\tfrac12x_2x-\tfrac14x_3' in dense(source.replace('&',''))
    assert r"G'=x^4+\tfrac35x_2x^2-\tfrac3{10}x_3x+\tfrac1{40}x_2^2+\tfrac1{10}x_4" in dense(source.replace('&',''))
assert 'Row 11 allows the triangle $235$ or the doubled edges $23,45$' in tex
assert 'need three copies of $23$, but only two are available' in tex
assert 'Row 12 has no disjoint doubled edges' in tex
assert '第11行で可能なのは三角形 $235$ または二重辺 $23,45$ の組' in ja
assert '辺 $23$ が三本必要だが、二本しかない' in ja and '第12行には互いに素な二重辺の組がなく' in ja
assert all("SD Lab LLC" in s and "10.5281/zenodo.25757693" in s
           for s in (ja,tex,meta,readme))
assert re.findall(r"^## (\d+)",ja,re.M)==list("1234")
assert tex.count(r"\begin{theorem}")==5 and tex.count(r"\begin{lemma}")==5
assert re.findall(r"^\*\*定理(\d+)",ja,re.M)==list("12345")
eq=[re.sub(r"\\label\{[^}]*\}","",f).strip() for f in
    re.findall(r"\\begin\{equation\}(.*?)\\end\{equation\}",tex,re.S)]
numbers=list(map(str,range(1,60)))
assert len(eq)==59
assert [f+r"\tag{"+i+"}" for f,i in zip(eq,numbers)]==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
assert len(ja.splitlines())==691 and all(v.count("$")%2==0 for v in ja.splitlines())
print("Japanese proof 691 lines. Four sections, five theorems, 59 matching displays, three references.")
assert all(digest(base/"data"/n)==d for n,d in [
    ("gap185.tsv","97ccf7742def6cbfeb8b45e2e26f985c15e7d700b5c731247e86bcbdca531359"),
    ("alternate185.log","b85c7ba8b18de77c0bba36a0cfdc9f1ca0c62d1d90a2a6848a21e2903cfc02ec"),
    ("moments185.log","7e098bb195adb12a632f466c81c27e47ed8952fd2c3ff10e3f6bff06d5939dc2")])
def records(path):
    return [list(map(int,r.split())) for r in read(path).splitlines() if r and r[0].isdigit()]
rows=records('results/quotient186.log')
assert len(rows)==len({tuple(r[:3]) for r in rows})==207
assert Counter(tuple(r[-3:]) for r in rows)=={(0,1,2):202,(0,1,3):5}
for name,keys0 in {
    "kernels186":["294 triples","both pure kernels nonzero: 11 PASS"],
    "extra186":["-1 1/3 -6/5 2/5 determinant -2/15 PASS","27 cases PASS"],
    "pairing186":["5 7 3 56","7 6 3 120","5 9 4 126","8 7 4 495"],
    "specialize186":["Partial derivatives PASS 5 10 11","Two factors PASS 9 12 15","a+b+c PASS"],
    "graphcheck186":["Row 11 need 2 maximum 1 units H2345,T235","Row 12 need 2 maximum 1 units T245,T345"],
    "quotient186":["Fourth tests 671","True 25","False 397","False 35","False 214"],
    "exception186":["consecutive determinant PASS"],
    "cross186":["at the gap: 294","0,1,3 or 0,1,4"],
    "mixed186":["169 residue identities 92697"],
    "checkpure186":["445 coefficients"],
    "pure186":["No admissible integer zero"],
    "boundary186":["E=8 80 all 430"],
    "cubic186":["441 edge vectors, 37 labelled-copy screens and 3 output tables"]}.items():
    assert all(k in read('results/'+name+'.log') for k in keys0)
assert len(records("results/extra186.log")) == 27
pairs = records("results/pairing186.log")
assert len(pairs)==4 and [sum(row[j] for row in pairs) for j in (4,5)]==[92,4159]
pure=records("results/pure186.log")
assert len(pure)==10 and [v[0] for v in pure]==list(range(5,15))
for h,deg,*roots in pure:
    assert f"{h}&{deg}&"+",".join(map(str,roots)) in eq[49]
out=table("results/gap186.tsv")
assert Counter((int(r["n"]),int(r["E"])) for r in out)=={
    (12,8):54,(12,10):57,(12,12):80,(15,8):26,(15,10):165,(15,12):48}
assert len(table("results/boundary186.tsv"))==80
ex=table("results/excluded186.tsv")
assert len(ex)==11 and all(r['row15']+r"&\texttt{"+r["profile"]+"}" in eq[50] for r in ex)
print("Three input digests, test counts, integer roots and candidate tables verified.")


def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==20
        assert [e[2] for e in pdf.get_toc()]==[2,6,11,16]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25757693"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==5
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25757693"]),
            "https://orcid.org/0009-0003-9273-9813"}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.186" in v and "PREPRINT" in v and
                   "30 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        for i,j in enumerate([2,6,8,11,16],1):
            assert f"Theorem{i}." in dense(pages[j-1])
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert all(r["profile"] in pages[15] for r in ex)
        assert "430" in pages[18] and "92697" in pages[19]
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja.splitlines()
        assert "1/15−1/5=−2/15." in dense(pages[9]) and "−2/25" not in raw
        assert "Row11allowsthetriangle235orthedoublededges23,45" in dense(pages[17])
        assert "needthreecopiesof23,butonlytwoareavailable" in dense(pages[17])
        assert "Row12hasnodisjointdoublededges" in dense(pages[17])
        assert "p5≤−35/2<−1" in dense(pages[17])
        assert raw.count("(")==raw.count(")")==457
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
main=base/"GST_v3.186_EN.pdf"
rawhash="a6c1b4a4cdd729c9795217060f1b1084b72ec9a78a6d72adb376ba4a07aa301d"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="de91d0cd37abcda8600adeefe61b226e6f9621737a78039bdd7f44c864eb6f89"
orig=inspect(main)
print("20 pages, 59 numbers, 457 parenthesis pairs, 5 external links and replay command verified.")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 20 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash
        print("Original build hash verified.")
