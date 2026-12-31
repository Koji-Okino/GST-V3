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
assert head == """Version: v3.187
Publication date: 2026-12-30
Resource type: Preprint
DOI: 10.5281/zenodo.25757846
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r"\subhead{Abstract}")[1].split(r"\subhead{Keywords}")[0].strip() == desc
refs = bib.splitlines()
dois=["10.5281/zenodo."+n for n in ["25757693","25741540","25741498"]]
assert len(refs)==3
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith(d)
    assert r in ja and r[3:].rsplit(' DOI ',1)[0] in tex
    assert r"\bref{"+d+"}" in tex and f"[{i}," in tex

assert title in ja and 'PREPRINT' in tex and '確定版' in ja
assert 'DRAFT' not in tex and 'Final distribution' in readme
assert '$A=i+1$, $B=j+1$' in tex and '$A=i+1$\u3001$B=j+1$' in ja
assert r'V^{n-p-1}P_{M-n}/(M-n)!' in tex and r'V^{n-p-1}P_{M-n}/(M-n)!' in ja
assert r'\operatorname{div}(wV_h)/w=H_h' in tex and r'\operatorname{div}(wV_h)/w' in ja
assert r'Section 3 proves (27) independently' in tex and '(-1)^D' in tex and '(-1)^D' in ja
assert len(ja.splitlines())==496 and tex.count(r'\begin{theorem}')==4
eq=re.findall(r'\\begin\{equation\}(.*?)\\end\{equation\}',tex,re.S)
jp=re.findall(r'\$\$(.*?)\\tag\{(\d+)\}\s*\$\$',ja,re.S)
numbers=[str(i) for i in range(1,40)]
assert [j for s,j in jp]==numbers and len(eq)==39
assert [dense(s) for s in eq]==[dense(s) for s,j in jp]
assert all(x in dense(eq[20]) for x in ['201&12&6&1&220'])
assert 'E_M(z)' in eq[21]
assert '422' in ja and '422' in tex and '72' in ja and '72' in tex
ex=table('results/excluded187.tsv')
assert [int(r['row15']) for r in ex]==[7,8,11,14,15,20,21,25]
assert all(r['profile'] in eq[-1] for r in ex)
assert read('results/boundary187.log')==read('results/reverse187.log')
for row in read('results/boundary187.log').splitlines()[1:9]:
    words=row.split()
    assert words[6]=='0'
    part='&'.join(words[:1]+[r'\texttt{'+words[1]+'}']+words[2:6]+words[7:])
    assert part in dense(eq[-1])
assert '106569&842&946&698&694&4' in dense(eq[-1])
fixed=read('results/fixed187.log').splitlines()[1:-2]
assert len(fixed)==220 and Counter(row.split()[3] for row in fixed)==dict(rank=201,pure=12,mac=7)
assert '1000 direct tests PASS' in read('results/direct187.log')
assert '30 319 85 141' in read('results/gcombined187.log')
assert '9 151 38' in read('results/gcombined187.log')
assert '132 10 1 6 1' in read('results/small187.log')
assert 'Resultant degree 498' in read('results/generic187.log')
assert read('results/wronskian187.log').count('23 58 95')==3
assert len(read('results/low187.log').splitlines())==18
assert "degree 369, no root modulo 97" in read("results/nodecheck187.log")
assert read("results/resolution187.log").endswith("Total 321\n")
assert "484 210" in read("results/levelcheck187.log")
assert "220 unbounded cases verified" in read("results/checkrank187.log")
assert "1000000009" in read("results/checkrank187.log")
assert Counter((x['n'],x['E']) for x in table('results/gap187.tsv'))=={
    ('12','8'):54, ('15','8'):18, ('12','10'):57, ('15','10'):165,
    ('12','12'):80, ('15','12'):48}
print("Metadata, 39 numbered equations, profile rows and computational totals OK")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==17
        assert [e[2] for e in pdf.get_toc()]==[2, 5, 9, 12, 14]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25757846"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==5
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25757846"]),
            "https://orcid.org/0009-0003-9273-9813"}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.187" in v and "PREPRINT" in v and
                   "30 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,5))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert all(r['profile'] in raw for r in ex)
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
main=base/"GST_v3.187_EN.pdf"
rawhash="867669184a022df9cd3092f501e815607019cadcc6d4dc2c4d1483513d76356d"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="98ca2e6292e97786808dab04ef87574f815e2cdf1b28810d2a1dc6e45e06ddc1"
orig=inspect(main)
print("17 pages, 39 equation numbers, parentheses and 5 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 17 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
