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
assert head == """Version: v3.192
Publication date: 2026-12-31
Resource type: Preprint
DOI: 10.5281/zenodo.25778047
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
dois=["10.5281/zenodo."+n for n in ["25777993","25757920","25757894","25757866","25757693"]]+["10.1016/j.aim.2014.05.007"]
assert len(refs)==6
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r in ja and f"[{i}," in tex and f"[{i}," in ja
    if i<6:
        assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith("DOI "+d)
        assert r[3:].rsplit(" DOI ",1)[0] in tex and r"\bref{"+d+"}" in tex
    else:
        assert r.endswith("https://doi.org/"+d) and r"\url{https://doi.org/"+d+"}" in tex
assert title in ja and "PREPRINT" in tex and "確定版" in ja
for env,jp,count in [("theorem","定理",4),("proposition","命題",2),("lemma","補題",3)]:
    assert tex.count(r"\begin{"+env+"}")==count
    assert all("**"+jp+str(n)+"**" in ja for n in range(1,count+1))
assert tex.count(r"\sect{")==5 and "Final distribution" in readme
eq=run_path(str(base/"code"/"integrity192.py"))["equations"](tex,ja)
numbers=[str(i) for i in range(1,61)]
assert len(ja.splitlines())==943
assert "15 checks" in readme and "42 files" in readme
assert "AUTO" not in ja
def lines(n):
    return read("results/"+n+".log").strip().splitlines()
terminal=table("data/terminal192.tsv")
small=table("data/projections192.tsv")
assert len(terminal)==88765 and len(small)==192
assert min(int(t["k"]) for t in terminal)==8
assert len({(t["i"],t["j"]) for t in terminal if int(t["q"])>30})==343
assert len(table("data/boundary190.tsv"))==51
for row in ["134600&422&44&892&3580&256","96236&395&44&608&2042&252","88765&343&44&608&2042&240","6&120&41&28805&905"]:
    assert row in tex and row.replace("&","|") in ja
assert "88573" in tex and "88,573" in ja
assert len(lines("search192"))==428 and "422 rows agree" in lines("lattice192")[0]
assert lines("project192")[-1]=="Remaining terminal triples 88573"
assert len(lines("small192"))==70 and lines("small192")[-1]=="Exact rank increases: 68"
for t in lines("small192")[1:-1]:
    assert int(t.split()[-1])==1+int(t.split()[-2])
assert len(lines("words192"))==47 and "36 exact" in lines("pole192")[0]
assert "2422" in lines("layers192")[-1] and "270" in lines("differences192")[0]
assert "44928" in lines("jet192")[-1] and "44928" in lines("profiles192")[-1]
assert "65537" in lines("profiles192")[-1] and "10009" in lines("jet192")[0]
assert len(lines("cross192"))==3 and all(str(n) in line for n,line in zip((192,68,54),lines("cross192"),strict=True))
assert len(lines("bareiss192"))==10 and "1665 42" in lines("bareiss192")[7] and "1707 41" in lines("bareiss192")[8]
assert lines("hermite192")[-1]=="retained rank 3 count 44928"
assert sum(int(t.split()[-1]) for t in lines("hermite192") if "rank 2" in t)==144
assert all(name in tex and name in ja and name in readme for name in ("cross192","bareiss192","hermite192"))
assert "RESEARCH DRAFT" not in tex and "研究初稿" not in ja
print("Metadata, 60 numbered and 6 unnumbered displays, counts and logs OK")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==38
        assert [e[2] for e in pdf.get_toc()]==[2, 4, 9, 21, 31]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25778047"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==9
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25778047"]),
            "https://orcid.org/0009-0003-9273-9813",url}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.192" in v and "PREPRINT" in v and
                   "31 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(abstract) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,5))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja.splitlines()
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert '88573' in pages[18] and '88573' in pages[19]
        assert '109 to 110' in pages[19] and '2422' in pages[29]
        assert '44928' in pages[36] and '10009' in pages[36]
        assert "144" in pages[36] and "hermite192.py" in dense(pages[36])
        assert "bareiss192.py" in dense(pages[29]) and "cross192.py" in dense(pages[19])
        assert url in dense(pages[-1]) and pages[25].count("⟨")==3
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
main=base/"GST_v3.192_EN.pdf"
rawhash="ca147a9b936f210eb9be6927a033dd0ff554bd965bbbf7d0daa2232a97101390"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="e53f92ee09548dc6e848513cab3e1506a8b79a124d52369dae6c6df6676facb6"
orig=inspect(main)
print("38 pages, 60 equation numbers, parentheses and 9 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 38 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
