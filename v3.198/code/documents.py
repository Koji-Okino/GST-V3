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
assert head == """Version: v3.198
Publication date: 2026-12-31
Resource type: Preprint
DOI: 10.5281/zenodo.25788211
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
literal=snippet.replace("$","").replace(r"2\le h\le10","2 <= h <= 10").replace("h<e","h < e")
literal=literal.replace("m>e","m > e").replace("q>m","q > m").replace("1,650,024","1650024").replace("k<h","k < h")
literal=literal.replace(r"0\le n<k","0 <= n < k").replace(r"\lfloor n/(e-1)\rfloor","floor(n/(e-1))")
assert literal.replace("^{11/72}","^(11/72)").replace("T^{-h}","T^(-h)")==abstract
refs=bib.splitlines()
dois=['10.5281/zenodo.25784034', '10.5281/zenodo.25784011', '10.5281/zenodo.25783939', '10.5281/zenodo.25757866', '10.5281/zenodo.25783921', '10.5281/zenodo.25778068', '10.5281/zenodo.25778047', '10.5281/zenodo.25757920']
assert len(refs)==8
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r in ja and f"[{i}," in tex and f"[{i}," in ja
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith("DOI "+d)
    assert r[3:].rsplit(" DOI ",1)[0] in tex and r"\bref{"+d+"}" in tex
assert title in ja and "PREPRINT" in tex and "\u78ba\u5b9a\u7248" in ja
for env,jp,count in [("theorem","\u5b9a\u7406",4),("proposition","\u547d\u984c",3)]:
    assert tex.count(r"\begin{"+env+"}")==count
    assert all("**"+jp+str(n)+"**" in ja for n in range(1,count+1))
assert tex.count(r"\sect{")==5
eq=run_path(str(base/"code"/"integrity198.py"))["equations"](tex,ja)
numbers=[str(i) for i in range(1,53)]
assert len(ja.splitlines())==652 and len(tex.splitlines())==762
assert r"Write $\mathcal C_h$ for the statement $C_h\in(C_1,\ldots,C_n)$" in tex
assert r"Interchange $K_j,K_k$ and divide all three quartics by two" in tex
assert r"We conjecture that this bound is sharp for coprime generators." in abstract
assert "10 checks" in readme and "35 files" in readme
with (base/"data/ten.tsv").open("rb") as f:
    assert sum(1 for _ in f)==1650024
for phrase in ["1,650,024","1,782,025,920","5/33","11/72","392","165,413","1034035200"]:
    assert phrase in tex and phrase in ja,phrase
assert "1782025920" in read("results/both198.log")
assert "1650024" in read("results/second198.log")
assert "Row 5 excluded when C is a whole fiber." in read("results/star198.log")
assert "independent 38" in read("results/moments198.log")
print("Metadata, 52 bilingual displays, counts and table inputs verified.")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==19
        assert [e[2] for e in pdf.get_toc()]==[2, 4, 9, 12, 16]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25788211"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==11
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25788211"]),
            "https://orcid.org/0009-0003-9273-9813",url}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.198" in v and "PREPRINT" in v and
                   "31 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        rendered=abstract.replace("T^(-h)","T−h").replace("<=","≤").replace("1650024","1,650,024").replace("^(11/72)","11/72").replace("k-1","k−1")
        rendered=rendered.replace("floor(n/(e-1))","\u230an/(e\u22121)\u230b")
        assert dense(rendered) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,5))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert "1,782,025,920" in pages[10] and "1,650,024" in pages[8]
        assert "392" in pages[17] and url in dense(pages[-1])
        assert "165" in pages[17] and "413" in pages[17]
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
main=base/"GST_v3.198_EN.pdf"
rawhash="656e9820d5ce3d3e668624bc3f1a67fad00a956f10ef2cca8297072ef2f42424"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="d062deba6a3b0919cf879f5e4d241684287856d00220a11591154a8f6349568a"
orig=inspect(main)
print("19 pages, 52 equation numbers, parentheses and 11 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 19 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
