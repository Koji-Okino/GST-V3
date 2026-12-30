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
assert head == """Version: v3.193
Publication date: 2026-12-31
Resource type: Preprint
DOI: 10.5281/zenodo.25778068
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
dois=["10.5281/zenodo."+n for n in ["25778047","25777993","25757894","25757693","25757920"]]
assert len(refs)==5
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r in ja and f"[{i}," in tex and f"[{i}," in ja
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith("DOI "+d)
    assert r[3:].rsplit(" DOI ",1)[0] in tex and r"\bref{"+d+"}" in tex
assert title in ja and "PREPRINT" in tex and "確定版" in ja
for env,jp,count in [("theorem","定理",5),("proposition","命題",3)]:
    assert tex.count(r"\begin{"+env+"}")==count
    assert all("**"+jp+str(n)+"**" in ja for n in range(1,count+1))
assert tex.count(r"\sect{")==6 and "Final distribution" in readme
eq=run_path(str(base/"code"/"integrity193.py"))["equations"](tex,ja)
numbers=[str(i) for i in range(1,49)]
assert len(ja.splitlines())==740
assert "20 checks" in readme and "55 files" in readme and "AUTO" not in ja
def lines(n):
    return read("results/"+n+".log").strip().splitlines()
for row in lines('bounds193')[:7]:
    assert row.replace(' ','&') in tex and row.replace(' ','|') in ja
assert "88573" in tex and "37130" in tex and "37,130" in ja
assert len(lines("search192"))==428 and "422 rows agree" in lines("lattice192")[0]
assert lines("search192")[4]=="edges 76636 forced terminals 77829 equalities 29003"
assert lines("screen193")[6]=="Remaining 37130 341"
assert len(table('data/remaining193.tsv'))==37130
r=table('data/projection193.tsv')
assert len(r)==239 and max(int(t['dim']) for t in r)==637
assert lines("rank193")[0]=="Exact rational increments 239" and '239' in lines('sparse193')[0]
a,b=lines('moments193'),lines('second193')
assert [x.split()[1] for x in [a[0],b[0]]]==['65537','65521']
assert lines('shifted193')==['Shifted recurrence modulo 65519, full column rank in 554 matrices.']
assert a[-1]==b[-1]=='Full rank 554 including 42 at k=8' and len(a)==len(b)==557
assert all(u.split()[:9]==v.split()[:9] for u,v in zip(a[2:-1],b[2:-1],strict=True))
assert '36' in lines("cliques193")[0] and '119684' in lines("cliques193")[1]
assert lines("descent193")[1].endswith('27700 8609 998')
assert '222564' in lines('mixed193')[-3] and sum(int(x.split()[-1]) for x in lines('mixed193')[:-3])==33
assert '2784' in lines("stars193")[-1] and '1768' in lines('chart193')[0]
assert '7&5&6&3&5&4' in tex and '7|5|6|3|5|4' in ja
print("Metadata, 48 numbered and 1 unnumbered displays, counts and logs OK")
assert lines("minors193")[-1]=="Matched all 554 minors modulo 65537."
assert "222564" in lines("triangular193")[0] and "33 valuation" in lines("triangular193")[0]
assert "2784" in lines("direct193")[-1] and "119684" in lines("sampling193")[-1]
assert "22 triples" in lines("screen193")[-1] and "i = j = 2" in lines("screen193")[-1]
assert all(v in tex and v in ja.replace(",", "") for v in ("65537","65521","65519","222564"))
assert "Renamed TSV headers detected after recomputing the manifest: 3" in lines("tamper193")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==30
        assert [e[2] for e in pdf.get_toc()]==[2, 4, 9, 12, 17, 23]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25778068"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==8
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25778068"]),
            "https://orcid.org/0009-0003-9273-9813",url}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.193" in v and "PREPRINT" in v and
                   "31 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(abstract) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,6))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja.splitlines()
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert '88573' in pages[14] and '37130' in pages[14]
        assert '480 to' in pages[15] and '2784' not in pages[15]
        assert '1768' in pages[28] and '29003' in pages[13]
        assert url in dense(pages[-1]) and '2632' in pages[27]
        assert "RESEARCH DRAFT" not in raw
        assert all(u in pages[-1] for u in ("65537", "65521", "65519"))
        assert "222564" in pages[21] and "triangular193.py" in dense(pages[21])
        assert "direct193.py" in dense(pages[28]) and "sampling193.py" in dense(pages[6])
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
main=base/"GST_v3.193_EN.pdf"
rawhash="327779692046cb0c97f366eec41995f569b31aab5a23da8ab6059c660cc40898"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="510ded0f2777e795d9544eeaf97b1985fe4c9e7cc93cbf591d1b8810596bec4c"
orig=inspect(main)
print("30 pages, 48 equation numbers, parentheses and 8 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 30 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
