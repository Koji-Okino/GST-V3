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
assert head == """Version: v3.200
Publication date: 2027-01-01
Resource type: Preprint
DOI: 10.5281/zenodo.25788270
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
abstract, repository = desc.rsplit("\n\n",1)
url = "https://github.com/Koji-Okino/GST-V3"
assert repository == """Research materials, source code, and reproducibility resources are available through the GST-V3 GitHub repository:
https://github.com/Koji-Okino/GST-V3"""
assert url in readme and url in ja and r"\url{"+url+"}" in tex
assert title in tex and title in readme and keys in tex
snippet=tex.split(r"\subhead{Abstract}")[1].split(r"\subhead{Keywords}")[0].strip()
literal=snippet.replace("$","").replace(r"\le","<=").replace(r"\ge",">=")
assert dense(literal)==dense(abstract)
refs=bib.splitlines()
dois=["10.5281/zenodo."+v for v in ("25788243","25757846","25741540","25788211","25784011")]
external="https://doi.org/10.1088/0305-4470/38/3/006"
assert len(refs)==6 and refs[-1].endswith(external)
assert refs[-1] in ja and refs[-1][3:].split("https:")[0] in tex
assert "[6," in tex and "[6," in ja and "5,299,276" in tex and "5,299,276" in ja
for i,(r,d) in enumerate(zip(refs[:5],dois,strict=True),1):
    assert r in ja and f"[{i}," in tex and f"[{i}," in ja
    assert r.startswith(f"{i}. Okino, K. ({2027 if i==1 else 2026}). ") and r.endswith("DOI "+d)
    assert r[3:].rsplit(" DOI ",1)[0] in tex and r"\bref{"+d+"}" in tex
assert title in ja and "PREPRINT" in tex and "確定版｜2027-01-01" in ja
assert tex.count(r"\begin{theorem}")==5 and tex.count(r"\sect{")==7
assert all(f"**定理{i}**" in ja for i in range(1,6))
eq=run_path(str(base/"code"/"integrity200.py"))["equations"](tex,ja)
numbers=[str(i) for i in range(1,59)]
assert len(ja.splitlines())==796 and len(tex.splitlines())==1160
assert '13 checks' in readme and '39 files' in readme
for phrase in ("27,764","17,522","2,962","2,149","241,439","2,649,638","15,897","31,794","1,275"):
    assert phrase in tex and phrase in ja,phrase
assert "Nonzero at each prime: 2649638" in read("results/factor200.log")
assert "High weights 241 one-dimensional 14" in read("results/high200.log")
assert "0c27e4fe0d393532d26c1760ec5c8fbac3c466fc8301b60e743ac1246078f8e1" in readme
assert "python -B code/replay.py --full --archive ../GST_v3.200_distribution.zip" in readme
print("Metadata, 58 bilingual displays and numerical summaries verified.")

core=run_path(str(base/'code'/'integrity200.py'))
values=core['example_values'](read('results/strip200.log'),read('results/example200.log'))
core['check_example'](tex,values,'en')
core['check_example'](ja,values,'ja')
# Rebuild the two numerical tables from their computation logs.
counts=[line.split() for line in read("results/factor200.log").splitlines()[2:6]]
assert len(counts)==4
for a,d,n,t in counts:
    n,t=f'{int(n):,}',f'{int(t):,}'
    assert f'{a}&${d}$&{n}&{t}' in tex and f'| {a} | ${d}$ | {n} | {t} |' in ja
quotients=[]
for row in read('results/quotient200.log').splitlines()[1:]:
    m,h,q,_,dim,last,_,_=row.split()
    fields=[m,h,q,dim,last]
    assert '&'.join(fields) in tex and '| '+' | '.join(fields)+' |' in ja
    quotients.append(''.join(fields))
assert len(quotients)==6
for script in ('shift200','factor200','betaH200'):
    assert read('results/'+script+'.log').strip().endswith('0c27e4fe0d393532d26c1760ec5c8fbac3c466fc8301b60e743ac1246078f8e1')
assert 'grid points 7 162' in read('results/rectangle200.log')
assert 'betaH200.cpp' in tex and 'betaH200.cpp' in ja

def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==28
        assert [e[2] for e in pdf.get_toc()]==[2,4,8,9,17,21,26]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25788270"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==9
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25788270"]),
            "https://orcid.org/0009-0003-9273-9813",url,external}
        pages=[p.get_text() for p in pdf]
        core['check_example'](pages[26],values,'en')
        assert all(row in dense(pages[26]) for row in quotients)
        for a,d,n,t in counts:
            assert a+d+f'{int(n):,}{int(t):,}' in dense(pages[23])
        raw="\n".join(pages)
        assert all("v3.200" in v and "PREPRINT" in v and
                   "1 January 2027" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        rendered=abstract.replace("<=","≤").replace(">=","≥").replace("-","−")
        assert dense(rendered) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,6))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert url in dense(pages[-1]) and "2,649,638" in pages[24]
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
main=base/"GST_v3.200_EN.pdf"
rawhash="78f35bb6b99f05ab1f1bbcbae4b438f0a448af6c9686665ca31e938aed5642a0"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="5b1468342f9bac31bc1433542b67cb2503e2a0e4482609af00e12960d7940a1c"
orig=inspect(main)
print("Example, all 32 ranks by weight, both tables and three transcript digests verified.")
print("28 pages, 58 equation numbers, parentheses and 9 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 28 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
