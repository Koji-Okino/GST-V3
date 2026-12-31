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
assert head == """Version: v3.195
Publication date: 2026-12-31
Resource type: Preprint
DOI: 10.5281/zenodo.25783939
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
assert snippet.replace("$","").replace(r"\le "," <= ").replace("h<e","h < e").replace("215,967","215967").replace("^{12}","^12")==abstract
refs = bib.splitlines()
dois=["10.5281/zenodo."+n for n in ["25783921","25778068","25778047","25757920","25757894","25741540","25757866"]]
assert len(refs)==7
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r in ja and f"[{i}," in tex and f"[{i}," in ja
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith("DOI "+d)
    assert r[3:].rsplit(" DOI ",1)[0] in tex and r"\bref{"+d+"}" in tex
assert title in ja and "PREPRINT" in tex and "確定版" in ja
for env,jp,count in [("theorem","定理",6),("proposition","命題",1)]:
    assert tex.count(r"\begin{"+env+"}")==count
    assert all("**"+jp+str(n)+"**" in ja for n in range(1,count+1))
assert tex.count(r"\sect{")==6
eq=run_path(str(base/"code"/"integrity195.py"))["equations"](tex,ja)
numbers=[str(i) for i in range(1,56)]
assert len(ja.splitlines())==762 and len(tex.splitlines())==1252
assert "13 checks" in readme and "47 files" in readme
assert sum(len(table(f"data/cert{h}.tsv")) for h in range(3,8))==215967
assert "Totals 215967 27616856 22036019" in read("results/ranks.log")
assert len(table("data/remaining194.tsv"))==33090
assert "After conductor alone 33056" in read("results/quadratic195.log")
for a in ["27,616,856","215,967","23,389","33,090","707106","10^{12}","9/16"]:
    assert a in tex and a in ja,a
assert "RESEARCH DRAFT" not in tex and "研究初稿" not in ja
assert "Total&215,967&341&11&2,346&---&---" in tex
assert "| 合計 | 215,967 | 341 | 11 | 2,346 | — | — |" in ja
assert "1000000007" in read("CROSSCHECK.md") and "1000000007" in read("results/cross195.log")
assert "All 51 221 121 393" in read("results/profiles195.log")
assert len(table("data/gap190.tsv"))==393
assert "CROSSCHECK.md" in tex and "CROSSCHECK.md" in ja
print("Metadata, 55 bilingual displays, counts and table inputs verified.")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==28
        assert [e[2] for e in pdf.get_toc()]==[2, 3, 10, 14, 17, 23]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25783939"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==10
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25783939"]),
            "https://orcid.org/0009-0003-9273-9813",url}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.195" in v and "PREPRINT" in v and
                   "31 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(abstract.replace('h-1','h−1').replace('<=','≤').replace('215967','215,967').replace('^','')) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,7))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert '33,090' in pages[14] and '215,967' in pages[15]
        assert '23,389' in pages[26] and url in dense(pages[-1])
        assert 'RESEARCH DRAFT' not in raw and 'CROSSCHECK.md' in pages[-1]
        assert 'Total215,967341112,346' in dense(pages[14])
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
main=base/"GST_v3.195_EN.pdf"
rawhash="0b7a8eaf82f5eb76a0e03e5a2031e1e7c1a9b6a5efaedf647d5f22b4a36070b0"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="586ad57573ff68cc306761edd0af1f68ab460cb52d5e539e7ff7fcf1db3d4c3e"
orig=inspect(main)
print("28 pages, 55 equation numbers, parentheses and 10 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 28 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
