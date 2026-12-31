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
assert head == """Version: v3.188
Publication date: 2026-12-30
Resource type: Preprint
DOI: 10.5281/zenodo.25757866
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r"\subhead{Abstract}")[1].split(r"\subhead{Keywords}")[0].strip() == desc
refs = bib.splitlines()
dois=["10.5281/zenodo."+n for n in ["25757846","25757693","25741540","25741498","25721065"]]
assert len(refs)==5
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith(d)
    assert r in ja and r[3:].rsplit(' DOI ',1)[0] in tex.replace('{','').replace('}','')
    assert r"\bref{"+d+"}" in tex and f"[{i}," in tex

assert title in ja and 'PREPRINT' in tex and '確定版' in ja
assert 'Final distribution' in readme
assert tex.count(r'\begin{theorem}')==4 and tex.count(r'\sect{')==5
eq=re.findall(r'\\begin\{equation\}(.*?)\\end\{equation\}',tex,re.S)
jp=re.findall(r'\$\$((?:(?!\$\$).)*?)\\tag\{(\d+)\}\s*\$\$',ja,re.S)
numbers=[str(i) for i in range(1,43)]
assert [j for s,j in jp]==numbers and len(eq)==42
assert [dense(s) for s in eq]==[dense(s) for s,j in jp]
assert r'J_MP&=P\capv^{M-i+1}B=\bigoplus_{n>M}Ab_n.' in dense(eq[25])
lead=r'b_n\equiv\frac{-c(-1)^{n-i-1}}{n-i}\binom{c-1}{n-i-1}b_iv^{n-i}\pmod{v^{n-i+1}B}.'
assert all(lead in dense(s) and r'v^{M-i}B' not in dense(s) for s in (ja,tex))
assert '1442 admissible triples, 15565 coefficients' in read('results/filtration188.log')
assert r'h-1\le (d-1)a+3' in eq[3] and 'W' in eq[6] and 'N' in eq[30]
assert r'\mathbf 1_{H\le5}' in eq[31] and '36200632320' in eq[41]
# The unnumbered fifth-tail certificate is given in full in both texts.
en5=re.findall(r'\\begin\{align\*\}(.*?)\\end\{align\*\}',tex,re.S)
ja5=re.findall(r'\$\\displaystyle (.*?)\$',ja)
assert len(en5)==2 and len(ja5)==7
def norm5(x):
    return dense(x).replace('&','').rstrip(',.')
assert [norm5(t) for group in en5 for t in group.split(r'\\')]==[norm5(t) for t in ja5]
assert r'\sum_{j=1}^5 R_jV_j=0' in tex and r'\sum_{j=1}^5 R_jV_j=0' in ja
assert len(ja.splitlines())==int(re.search(r'(\d+) lines in PROOF_ja.md',readme).group(1))
assert all(token not in tex+ja for token in ['DRAFT 01','研究初稿','draft_01'])
assert '16 checks' in readme and '45 files' in readme
assert '179 pairs verified' in read('results/free188.log')
assert '94080 transitions' in read('results/transitions188.log')
assert '86400 edge orders' in read('results/transitions188.log')
assert 'All 18 rows agree' in read('results/allocations188.log')
assert read('results/boundary188.log')==read('results/reverse188.log')
ex=table('results/excluded188.tsv')
assert len(ex)==18 and [int(r['row15']) for r in ex]==list(range(1,19))
initial=table('data/gap187.tsv')
assert [dict(x,row15=str(i+1)) for i,x in enumerate(r for r in initial if (r['n'],r['E'])==('15','8'))]==ex
assert len(initial)==422
rows=table('results/gap188.tsv')
assert rows==[r for r in initial if (r['n'],r['E'])!=('15','8')]
assert [r for r in rows if r['E']=='8']==table('results/boundary188.tsv')
assert Counter((r['n'],r['E']) for r in rows)=={
    ('12','8'):54, ('12','10'):57, ('12','12'):80, ('15','10'):165, ('15','12'):48}
walks=read('results/boundary188.log').splitlines()[1:19]
assert len(walks)==18
for i,(line,row) in enumerate(zip(walks,ex),1):
    num,profile,*values=line.split()
    assert int(num)==i and profile==row['profile']
    assert int(values[3])==sum(map(int,values[4:]))
for j,x in enumerate([427974,20345,201450,198978,47650,149432,216,1680]):
    assert sum(int(line.split()[2+j]) for line in walks)==x
    assert str(x) in tex and str(x) in ja.replace(',','')
coeff=table('results/coeff188.tsv')
assert len(coeff)==1147
counts=Counter((int(r['h']),int(r['dependent'])) for r in coeff)
for i,(a,b) in enumerate(zip([16,12,6,5,3,2],[552,248,159,87,43,14]),5):
    assert counts[i,1]==a and counts[i,0]==b
assert '9 pairs 51 generators 213 weights' in read('results/kernels188.log')
assert '1147 integer reductions matched' in read('results/integer188.log')
assert '1147 exact tests' in read('results/direct188.log')
assert read('results/mixed188.log').count('verified')==1
assert read('results/mixedtail188.log').count('verified')==3
assert read('results/orientation188.log').count('admissible 0')==4
assert read('results/pure188.log').count('admissible b []')==4
print("Metadata, 42 numbered equations, corrected filtration in (26), fifth-tail certificate, four tables and totals OK")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==22
        assert [e[2] for e in pdf.get_toc()]==[2, 4, 6, 11, 18]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25757866"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==7
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25757866"]),
            "https://orcid.org/0009-0003-9273-9813"}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.188" in v and "PREPRINT" in v and
                   "30 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert 'JMP=P∩vM−i+1B=' in dense(pages[11])
        assert 'bMhasorderM−i,whilebM+1hasorderM−i+1.' in dense(pages[11])
        assert dense(desc) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,5))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja.splitlines()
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
main=base/"GST_v3.188_corrected_EN.pdf"
rawhash="59b57424dfa809b616b63cc902698b474b3a83c1f623c243fe8426096ee48a90"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="ddab429b6562ee7719296b9553bc19d6c1273074c6b9c68cb96c5c5b30160424"
orig=inspect(main)
print("22 pages, 42 equation numbers, parentheses and 7 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 22 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
