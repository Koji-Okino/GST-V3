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
assert head == """Version: v3.196
Publication date: 2026-12-31
Resource type: Preprint
DOI: 10.5281/zenodo.25784011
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
literal=snippet.replace("$","").replace(r"\le "," <= ").replace("h<e","h < e")
literal=literal.replace(r"\ge "," >= ").replace("481,371","481371")
assert literal.replace("^{3/2}","^(3/2)").replace("^{16/79}","^(16/79)")==abstract
refs = bib.splitlines()
dois=["10.5281/zenodo."+n for n in ["25783939","25778047","25778068","25783921","25757894","25741540","25757866","25757920"]]
assert len(refs)==8
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r in ja and f"[{i}," in tex and f"[{i}," in ja
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith("DOI "+d)
    assert r[3:].rsplit(" DOI ",1)[0] in tex and r"\bref{"+d+"}" in tex
assert title in ja and "PREPRINT" in tex and "確定版" in ja
for env,jp,count in [("theorem","定理",6),("lemma","補題",1),("proposition","命題",1)]:
    assert tex.count(r"\begin{"+env+"}")==count
    assert all("**"+jp+str(n)+"**" in ja for n in range(1,count+1))
assert tex.count(r"\sect{")==6
eq=run_path(str(base/"code"/"integrity196.py"))["equations"](tex,ja)
numbers=[str(i) for i in range(1,44)]
assert len(ja.splitlines())==676 and len(tex.splitlines())==1222
assert "13 checks" in readme and "39 files" in readme
with (base/"data/cert8.tsv").open("rb") as f:
    assert sum(1 for _ in f)==481372
for phrase in ["481,371","707,562","215,291","16/79","10^{12}","998","393"]:
    assert phrase in tex and phrase in ja,phrase
assert read("results/same8.log")==read("results/rank8.log")+(
    "Matched all 122749605 entries before elimination, all masks and signed minors.\n")
assert "Gcd of six coefficients of Pi in Z[v] is 16." in read("results/star196.log")
assert "Partial node choices for the first power sum: 150" in read("results/tensor196.log")
assert "Shifted-column determinants through r=60, both residues matched: 139" in read("results/moments196.log")
assert "Final distribution" in readme and "PREPRINT" in tex
assert "common kernel" in tex and "共通核" in ja
assert "S=\\max(ie,jm,r-2ij)<r" in tex and "S=\\max(ie,jm,r-2ij)<r" in ja
assert "m'=m-ze>B/2+5n+p>e" in tex and "m'=m-ze>B/2+5n+p>e" in ja
assert "481371 nonzero minors" in read("results/other8.log")
assert "Integer gcd 1." in read("results/star196.log")
assert "States by two methods 142995" in read("results/bounds196.log")
assert "Index 8 direct ideal tests 50" in read("results/ideals196.log")
assert "Leading residues and vanishing classes: 7680" in read("results/mix196.log")
print("Metadata, 43 bilingual displays, counts and table inputs verified.")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==30
        assert [e[2] for e in pdf.get_toc()]==[2, 3, 7, 14, 18, 24]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25784011"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==11
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25784011"]),
            "https://orcid.org/0009-0003-9273-9813",url}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.196" in v and "PREPRINT" in v and
                   "31 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        rendered=abstract.replace("h-1","h−1").replace("<=","≤").replace(">=","≥").replace("481371","481,371")
        rendered=rendered.replace("^(16/79)","16/79").replace("^(3/2)","3/2").replace("^2","2")
        assert dense(rendered) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,7))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert '481,371' in pages[13] and '707,562' in pages[16]
        assert '11,552' in dense(pages[28]) and url in dense(pages[-1])
        assert "PREPRINT" in raw and "CROSSCHECK.md" in pages[15]
        assert "common kernel" in pages[4] and "entry by entry" in pages[15]
        assert "gcd16" in dense(pages[27]) and "RESEARCH DRAFT" not in raw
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
main=base/"GST_v3.196_EN.pdf"
rawhash="5441f5520545f79e1314b97c2b63871ccac318c91d10059992e0a97af3e9f7dd"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="b1ad349eccdec02e0ea65503b32e538470dda2ca1bcb7745960535307ddf739d"
orig=inspect(main)
print("30 pages, 43 equation numbers, parentheses and 11 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 30 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
