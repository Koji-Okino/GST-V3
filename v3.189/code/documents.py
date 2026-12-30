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
assert head == """Version: v3.189
Publication date: 2026-12-30
Resource type: Preprint
DOI: 10.5281/zenodo.25757894
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r"\subhead{Abstract}")[1].split(r"\subhead{Keywords}")[0].strip() == desc
refs = bib.splitlines()
dois=["10.5281/zenodo."+n for n in ["25757866","25757846","25741540","25757693","25741498","25707388","25707361"]]
assert len(refs)==7
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith(d)
    assert r in ja and r[3:].rsplit(' DOI ',1)[0] in tex.replace('{','').replace('}','')
    assert r"\bref{"+d+"}" in tex and f"[{i}," in tex

assert title in ja and 'PREPRINT' in tex and '確定版' in ja
assert 'Final distribution' in readme
assert tex.count(r'\begin{theorem}')==7 and tex.count(r'\sect{')==5
eq=run_path(str(base/'code'/'integrity189.py'))['equations'](tex,ja)
numbers=[str(i) for i in range(1,67)]
assert len(ja.splitlines())==969 and '969 lines' in readme
assert '22 checks' in readme and '64 files' in readme
assert 'M-i+1' in eq[32] and 'M-i}B' not in tex+ja
assert r'\operatorname{Hilb}_{C}' in eq[29] and r'\max(n-j,0)' in eq[20]
assert r'Q_{ij}' in eq[54] and r'F_*-F_i' in eq[59] and '3A+' in tex
assert '17875' in tex and '17,875' in ja
closed=table('results/projection189.tsv')
remaining=table('results/screen189.tsv')
todo=table('results/open189.tsv')
assert len(todo)==17874 and todo==[z for z in remaining if tuple(int(z[k]) for k in 'emq')!=(7,9,24)]
assert Counter((z['i']=='1',z['j']=='1') for z in todo)=={(False,True):8944,(True,False):865,(False,False):8065}
assert [max(int(z[k]) for z in todo) for k in 'emq']==[38,254,5081]
assert '17874' in desc and '17875' in desc and '17,874' in ja
assert '17874' in tex.split('\\end{theorem}')[1]
assert '189 to 190' in read('results/small189.log')
assert '401 weight ranks' in read('results/pairing189.log')
assert '36/7 -36/49' in read('results/exchange189.log')
assert '72 determinant tests OK' in read('results/jets189.log')
assert 'both together: 66 each' in read('results/tamper189.log')
assert '斉次持ち上げ' in ja and 'homogeneous lift of weight' in tex
assert '3z\\le8' in ja and '3z\\le8' in tex
assert '36/49' in ja and '36/49' in tex
assert len(closed)==813 and len(remaining)==17875
assert len({(z['e'],z['m'],z['q']) for z in closed+remaining})==18688
assert sum(int(z['i'])*int(z['j'])==0 for z in closed)==234
assert all(int(z['columns'])==int(z['rank'])+int(z['pair_rank']) for z in closed)
assert sum(bool(int(z['pair_rank'])) for z in closed)==222
assert [max(int(z[k]) for z in remaining) for k in 'emq']==[38,254,5081]
assert all((int(z['e'])<24 or int(z['m'])<40) and 5<=int(z['k'])<=23 and
           int(z['i'])*int(z['j'])>0 for z in remaining)
assert '813 rank certificates' in read('results/audit189.log')
assert '2757 intersection series' in read('results/meet189.log')
assert 'Before overlap, mixed triples 17875' in read('results/reduce189.log')
assert 'after overlap 17874' in read('results/carry189.log')
assert '18 additional cases 175' in read('results/carry189.log')
assert len(table('data/coeff188.tsv'))==1147
assert read('results/slots189.log').count(' OK')==4
assert read('results/quartic189.log').count(' OK')==4
assert read('results/boundary189.log')==read('results/reverse189.log')
orig=table('data/gap188.tsv')
ex=table('results/excluded189.tsv')
kept=table('results/gap189.tsv')
assert len(orig)==404 and len(kept)==399
assert [int(x['row188']) for x in ex]==[1,5,83,147,191]
assert all(all(x[k]==v for k,v in orig[int(x['row188'])-1].items()) for x in ex)
assert kept==[x for j,x in enumerate(orig,1) if j not in (1,5,83,147,191)]
assert Counter((x['n'],x['E']) for x in kept)=={
    ('12','8'):52, ('12','10'):56, ('12','12'):78, ('15','10'):165, ('15','12'):48}
ini=table('data/boundary188.tsv')
assert [x for x in orig if x['E']=='8']==ini
assert [x for x in kept if x['E']=='8']==table('results/boundary189.tsv')
walks=[line.split() for line in read('results/boundary189.log').splitlines()[1:55]]
assert all(int(row[0])==j and ini[j-1]['profile']==row[1] for j,row in enumerate(walks,1))
assert [sum(int(row[k]) for row in walks) for k in range(2,7)]==[18222,1385,868,220,648]
assert [(int(r[0]),*map(int,r[4:])) for r in walks if int(r[4])]==[(30,616,204,412),(33,176,0,176),(38,76,16,60)]
assert read('results/allocations189.log').splitlines()[1].split()==[r[2] for r in walks]
assert '868 complete walks' in read('results/compare189.log')
assert '15 mixed quotients 401 weight ranks' in read('results/mixed189.log')
assert '6981 exact specializations' in read('results/tail189.log')
assert '14 examples 121 minimal' in read('results/generators189.log')
assert '3110 triples 75 pairs' in read('results/large189.log')
assert read('results/cross189.log').count('integer roots >=8 []')==7
assert re.findall(r'degree (\d+) integer roots',read('results/large189.log'))=='102 63 21 12 9 2 293'.split()
print("Metadata, 66 paired displays, coefficient ranges, three profile tables and totals OK")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==41
        assert [e[2] for e in pdf.get_toc()]==[2, 9, 20, 28, 33]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25757894"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==9
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25757894"]),
            "https://orcid.org/0009-0003-9273-9813"}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.189" in v and "PREPRINT" in v and
                   "30 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,8))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja.splitlines()
        assert "⌈" in pages[6].split("H ≥")[-1] and "⌉" in pages[6].split("H ≥")[-1]
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert '17874' in pages[8] and all(x in pages[18] for x in ['17875','17874','8944','865','8065'])
        assert '36/49' in pages[31]
        assert 'PREPRINT' in raw and 'DRAFT' not in raw
        assert raw.count("(")==raw.count(")")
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
main=base/"GST_v3.189_EN.pdf"
rawhash="ae21d02dc5671d7cda28c4581cd89601ace542756e76048f61175ae8b339add3"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="38507621ec3f0ba863aed0c5c68db4d190a7586e2382fff35cf35850d7181e4e"
orig=inspect(main)
print("41 pages, 66 equation numbers, parentheses and 9 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 41 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
