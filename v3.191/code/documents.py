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
assert head == """Version: v3.191
Publication date: 2026-12-31
Resource type: Preprint
DOI: 10.5281/zenodo.25777993
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
abstract, repository = desc.rsplit("\n\n",1)
url = "https://github.com/Koji-Okino/GST-V3"
assert repository == """Research materials, source code, and reproducibility resources are available through the GST-V3 GitHub repository:
https://github.com/Koji-Okino/GST-V3"""
assert url in readme and url in ja and r"\url{"+url+"}" in tex
assert title in tex and title in readme and keys in tex
assert tex.split(r"\subhead{Abstract}")[1].split(r"\subhead{Keywords}")[0].strip() == abstract
refs = bib.splitlines()
dois=["10.5281/zenodo."+n for n in ["25757920","25757894","25757866","25757693"]]
assert len(refs)==4
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith(d)
    assert r in ja and r[3:].rsplit(' DOI ',1)[0] in tex.replace('{','').replace('}','')
    assert r"\bref{"+d+"}" in tex and f"[{i}," in tex


assert title in ja and 'PREPRINT' in tex and '確定版' in ja
assert tex.count(r'\begin{theorem}')==5 and tex.count(r'\begin{proposition}')==2
assert tex.count(r'\sect{')==5 and 'Final distribution' in readme
eq=run_path(str(base/'code'/'integrity191.py'))['equations'](tex,ja)
numbers=[str(i) for i in range(1,37)]

assert len(ja.splitlines())==597
assert '13 checks' in readme and '38 files' in readme
def lines(name):
    return read('results/'+name+'.log').strip().splitlines()
def check_readings(en,jp):
    assert "$(h_1/C)^{(d-1)Q}$" in en and "$(h_1/C)^{(d-1)Q}$" in jp
    assert "For $j=0$ we have $ab-a-b-Q=ia$" in en and "$j=0$ なら $ab-a-b-Q=ia$" in jp
    assert "the pure node map identifies" in en and "純粋型の節点写像" in jp
    assert "[2, pp.~6--7]" in en and "[2, 6–7頁]" in jp
    assert "For $j>0$ use the kernel decomposition" in en and "[2, (20)] の直前の核の分解" in jp
    assert 'By[2,(19)]itsimageliesin' in dense(en) and '[2,(19)]により像が' in dense(jp)
    assert 'For[2,(22)]usebothchoicesintheparagraphfollowingthatequation.' in dense(en)
    assert '[2,(22)]では式の直後にある二通りの群の選択' in dense(jp)
    assert 'Supposethefixeddataadmitarealization,' in dense(en)
    assert '**命題2**固定データが実現可能で' in dense(jp)
check_readings(tex,ja)
assert lines('shifted191')==['Shifted recurrence modulo 65519, full column rank in 1589 matrices.']
cross=lines('cross191')
assert '1589 by final index' in cross[0] and '79 of 79' in cross[1]
assert cross[2].endswith('184f88b5cfe718ceb08d3105d9fb22dd73dd7ee08a970642d4f897f0dbcb9be0')
assert '6500 groups 23928886 triples' in cross[3]
assert len(cross[5:])==79
assert sha256(('\n'.join(cross[5:])+'\n').encode('ascii')).hexdigest()==cross[2].split()[-1]
assert all(int(t.split()[-1])==1+int(t.split()[-2]) for t in cross[5:])
pure=lines('check_pure191')[1:]
assert len(pure)==62 and all(int(t.split()[6])==sum(map(int,t.split()[-2:])) for t in pure)
sweep=[tuple(map(int,t.split())) for t in lines('sweep191')]
assert len(sweep)==1589 and len(set(t[:3] for t in sweep))==1589
assert all(t[-2]==t[-1] and t[5]<=80 for t in sweep)
assert '832&137&348&120&117&12&23' in tex and '832|137|348|120|117|12|23' in ja
box=lines('box191')
assert len(box)==6502 and sum(int(t.split()[2]) for t in box[1:-1])==23928886
assert box[-1]=='total 23928886 maxima e m q r i j k 201 7752 814670 47104 114 113 3422'
assert '23928886' in tex and '23,928,886' in ja and '6500' in tex and '6,500' in ja
assert lines('direct191')==lines('layers191')[4:8]
assert '62 generator weights' in lines('layers191')[-1]
assert 'four rational identities' in lines('mixed191')[0]
assert '419 ranks 386 392 393' in lines('example191')[0]
assert len(lines('motion191'))==6
assert len(table('data/boundary190.tsv'))==51
assert [int(t.split()[-1]) for t in lines('star191') if t.startswith('Row ')]==[3,3,4,4,3,2]
assert '3&3&4&4&3&2' in tex and '3|3|4|4|3|2' in ja
print("Metadata, 36 numbered and 5 unnumbered displays, counts and logs OK")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==27
        assert [e[2] for e in pdf.get_toc()]==[2, 3, 6, 16, 23]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25777993"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==7
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25777993"]),
            "https://orcid.org/0009-0003-9273-9813",url}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.191" in v and "PREPRINT" in v and
                   "31 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(abstract) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,6))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja.splitlines()
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert '23928886' in pages[14] and '1589' in pages[13]
        assert 'By[2,(19)]itsimageliesin' in dense(pages[14])
        assert 'For[2,(22)]usebothchoicesintheparagraphfollowingthatequation.' in dense(pages[14])
        assert 'Supposethefixeddataadmitarealization,' in dense(pages[24])
        assert '65519' in pages[26] and '79 mixed tests' in pages[26]
        assert 'Theorem5.' in dense(pages[23])
        assert url in dense(pages[-1])
        assert 'Itsleadingcoefficientisaunit' in dense(pages[11])
        assert 'thepurenodemapidentifies' in dense(pages[12])
        assert 'Forj>0usethekerneldecomposition' in dense(pages[12])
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
main=base/"GST_v3.191_EN.pdf"
rawhash="d21e59578ffeeb0347b601c7e8ad3c7519b03e10d6f7484727cb2c261ed545cb"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="2bc041b5a86bb51a33494ecb52b2cd2e509c7367928fb9a221f31267cabf3f82"
orig=inspect(main)
print("27 pages, 36 equation numbers, parentheses and 7 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 27 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
