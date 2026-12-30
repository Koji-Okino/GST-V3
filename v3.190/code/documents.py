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
assert head == """Version: v3.190
Publication date: 2026-12-30
Resource type: Preprint
DOI: 10.5281/zenodo.25757920
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r"\subhead{Abstract}")[1].split(r"\subhead{Keywords}")[0].strip() == desc
refs = bib.splitlines()
dois=["10.5281/zenodo."+n for n in ["25757894","25741540","25757866"]]
assert len(refs)==3
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith(d)
    assert r in ja and r[3:].rsplit(' DOI ',1)[0] in tex.replace('{','').replace('}','')
    assert r"\bref{"+d+"}" in tex and f"[{i}," in tex


assert title in ja and 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja
assert tex.count(r'\begin{theorem}')==3 and tex.count(r'\begin{proposition}')==2
assert tex.count(r'\sect{')==4 and 'Final distribution' in readme
eq=run_path(str(base/'code'/'integrity190.py'))['equations'](tex,ja)
numbers=[str(i) for i in range(1,45)]
assert len(ja.splitlines())==655 and '655 lines' in readme
assert '13 checks' in readme and '47 files' in readme
data=table('results/fifth190.tsv')
assert len(data)==17874 and '17874' in desc and '17,874' in ja
assert [max(int(z[k]) for z in data) for k in ('e','m','q','r')]==[38,254,5081,921]
H=[z for z in data if z['test'][0]=='H']
assert Counter((min(int(z['e']),9),int(z['rank23']),int(z['rank24'])) for z in H)=={
    (6,63,78):492,(7,96,115):1586,(8,126,155):978,(9,155,189):13875}
for kind,counts in enumerate([[7540,948,244,212],[645,84,71,65],[6302,1412,282,69]]):
    group=[z for z in data if (0 if z['j']=='1' else 1 if z['i']=='1' else 2)==kind]
    assert Counter(z['test'] for z in group)==dict(zip(('H17','H20','S14','D'),counts))
    assert ('&'.join(map(str,counts+[sum(counts)]))) in tex
    assert ('|'.join(format(k,',') for k in counts+[sum(counts)])) in ja
assert len([z for z in data if int(z['r'])<=60 and z['test']=='D'])==331
for f in ('fifth190','second190'):
    assert 'Certified 17874 distinct triples' in read('results/'+f+'.log')
assert '343 347 348' in read('results/example190.log')
assert 'Matched 200 entries' in read('results/spot190.log')
assert '3460 triples, 56149' in read('results/series190.log')
assert '9 kernel checks with 83' in read('results/kernel190.log')
assert '67 cases' in read('results/minimal190.log') and '271 cases' in read('results/minimal190.log')
prev=table('data/gap189.tsv')
now=table('results/gap190.tsv')
bound=table('results/boundary190.tsv')
assert len(prev)==399 and len(now)==393 and len(bound)==51
assert [z for z in now if z['E']=='8']==bound
assert [j for j,z in enumerate(prev,1) if z not in now]==[1,9,19,186,187,195]
assert '011114444011112' in tex and '011114444011112' in ja
assert '393' in desc and '51&221&121&393' in tex and '51|221|121|393' in ja
assert 'Confirmed 17874 assignments' in read('results/centered190.log')
assert '1028970 determinant terms, 336 scalar columns' in read('results/centered190.log')
assert '18 rational identities checked' in read('results/symbolic190.log')
assert '137 139 142 145 147 150' in read('results/incidence190.log')
for row,case in [(186,1),(1,2),(9,2),(19,2),(187,3),(195,3)]:
    record=prev[row-1]
    fields=[str(case),str(row),record['n'],record['E'],record['profile']]
    assert '&'.join(fields[:-1])+r'&\texttt{'+fields[-1]+'}' in tex
    assert '|'.join(fields) in ja
    assert ' '.join([str(row)]+fields[2:]+[str(case)]) in read('results/incidence190.log')
assert 'research draft' not in (tex+ja+meta).lower()
print("Metadata, 44 numbered and 5 unnumbered paired displays, ranks and profile counts OK")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==24
        assert [e[2] for e in pdf.get_toc()]==[2, 5, 10, 17]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25757920"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==5
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25757920"]),
            "https://orcid.org/0009-0003-9273-9813"}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.190" in v and "PREPRINT" in v and
                   "30 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,4))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja.splitlines()
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert '17874' in pages[7] and '393' in pages[22]
        assert '65537' in pages[23] and '1028970' in pages[23]
        assert all(prev[i-1]['profile'] in dense(pages[22]) for i in [1,9,19,186,187,195])
        assert 'Theorem3.' in dense(pages[16])
        assert raw.count("(")==raw.count(")")
        assert all(v.count("(")==v.count(")") for v in pages)
        assert "\ufffd" not in raw and all(ord(c)>=32 or c=="\n" for c in raw)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$",raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text("blocks"))
        margin=[''.join(v['text'] for v in l['spans']) for p in pdf
                for b in p.get_text('dict')['blocks'] if b['type']==0 for l in b['lines']
                if l['bbox'][0]>480]
        assert [u[1:-1] for u in margin if re.fullmatch(r'\(\d+\)',u)]==numbers
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest()
                      for d in (100,200)]) for p in pdf]


parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument("--strict",action="store_true")
parser.add_argument("builds",type=Path,nargs="*")
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error("--strict requires a fresh PDF build")
main=base/"GST_v3.190_EN.pdf"
rawhash="906eae99e574f905611f85473dc4b56ebf3c86ef86baa3cf8294f61913dcec39"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="2e5faced3a15a2781a868ee0fad12b5783d246a94f12efc842bd1b5659ce0f7f"
orig=inspect(main)
print("24 pages, 44 equation numbers, parentheses and 5 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 24 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
