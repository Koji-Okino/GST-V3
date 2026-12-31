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
assert head == """Version: v3.197
Publication date: 2026-12-31
Resource type: Preprint
DOI: 10.5281/zenodo.25784034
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
literal=snippet.replace("$","").replace(r"2\le h\le9","2 <= h <= 9").replace("h<e","h < e")
literal=literal.replace("m>e","m > e").replace("q>m","q > m").replace("707,562","707562")
assert literal.replace("^{9/46}","^(9/46)").replace("T^{-h}","T^(-h)")==abstract
refs=bib.splitlines()
dois=['10.5281/zenodo.25784011', '10.5281/zenodo.25741540', '10.5281/zenodo.25757920', '10.5281/zenodo.25757866', '10.5281/zenodo.25783939', '10.5281/zenodo.25757894', '10.5281/zenodo.25783921', '10.5281/zenodo.25778047', '10.5281/zenodo.25778068']
assert len(refs)==9
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r in ja and f"[{i}," in tex and f"[{i}," in ja
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith("DOI "+d)
    assert r[3:].rsplit(" DOI ",1)[0] in tex and r"\bref{"+d+"}" in tex
assert title in ja and "PREPRINT" in tex and "確定版" in ja
assert "RESEARCH DRAFT" not in tex and "研究初稿" not in ja
assert "$N=em$" in tex and "$N=em$" in ja and "$f=N-e-m$" in tex and "$f=N-e-m$" in ja
for triple in ("(23,28,27)", "(23,26,26)"):
    assert triple in tex and triple in ja and triple in read("results/star197.log").replace(" ", "")
for env,jp,count in [("theorem","定理",5),("proposition","命題",3)]:
    assert tex.count(r"\begin{"+env+"}")==count
    assert all("**"+jp+str(n)+"**" in ja for n in range(1,count+1))
assert tex.count(r"\sect{")==7
eq=run_path(str(base/"code"/"integrity197.py"))["equations"](tex,ja)
numbers=[str(i) for i in range(1,43)]
assert len(ja.splitlines())==619 and len(tex.splitlines())==826
assert "14 checks" in readme and "41 files" in readme
with (base/"data/cert9.tsv").open("rb") as f:
    assert sum(1 for _ in f)==707563
for phrase in ["707,562","404,725,464","1,650,024","17/87","9/46","392","1009","948"]:
    assert phrase in tex and phrase in ja,phrase
assert read("results/same9.log").endswith(read("results/rank9.log"))
assert "404725464" in read("results/same9.log")
assert "1650024" in read("results/next197.log")
assert "Row 11 excluded." in read("results/star197.log")
assert "independent 22" in read("results/moments9.log")
assert "10 11 10 22" in read("results/square197.log")
print("Metadata, 42 bilingual displays, counts and table inputs verified.")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==24
        assert [e[2] for e in pdf.get_toc()]==[2, 3, 7, 10, 12, 16, 20]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25784034"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==12
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25784034"]),
            "https://orcid.org/0009-0003-9273-9813",url}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.197" in v and "PREPRINT" in v and
                   "31 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        rendered=abstract.replace("T^(-h)","T−h").replace("<=","≤").replace("707562","707,562").replace("^(9/46)","9/46")
        assert dense(rendered) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,6))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert "404,725,464" in pages[13] and "1,650,024" in pages[14]
        assert "392" in pages[19] and url in dense(pages[-1])
        assert "1009" in pages[22] and "948" in pages[22]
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
main=base/"GST_v3.197_EN.pdf"
rawhash="2c90e3ec3a042ad8e49f55f75c56879a61e38a4704c5b05f7f11a58df5e302c0"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="27f5314d089e303d8a6fb4ecd1cadc204cbc8926f4497e177d15d154304240b6"
orig=inspect(main)
print("24 pages, 42 equation numbers, parentheses and 12 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 24 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
