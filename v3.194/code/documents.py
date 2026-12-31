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
assert head == """Version: v3.194
Publication date: 2026-12-31
Resource type: Preprint
DOI: 10.5281/zenodo.25783921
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
assert snippet==abstract.replace("4n cubed over 27","$4n^3/27$").replace("e/n","$e/n$").replace("33090","33,090")
refs = bib.splitlines()
dois=["10.5281/zenodo."+n for n in ["25778068","25778047","25757894","25757920"]]
assert len(refs)==4
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r in ja and f"[{i}," in tex and f"[{i}," in ja
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith("DOI "+d)
    assert r[3:].rsplit(" DOI ",1)[0] in tex and r"\bref{"+d+"}" in tex
assert title in ja and "PREPRINT" in tex and "確定版" in ja
for env,jp,count in [("theorem","定理",7),("proposition","命題",1)]:
    assert tex.count(r"\begin{"+env+"}")==count
    assert all("**"+jp+str(n)+"**" in ja for n in range(1,count+1))
assert tex.count(r"\sect{")==7 and "Final distribution" in readme
eq=run_path(str(base/"code"/"integrity194.py"))["equations"](tex,ja)
numbers=[str(i) for i in range(1,77)]
assert len(ja.splitlines())==943
assert "15 checks" in readme and "43 files" in readme and "AUTO" not in ja

assert "PREPRINT" in tex and "DRAFT" not in tex
assert "C_\\delta=8+2\\max(1,3/\\delta)" in tex and "C_\\delta=8+2\\max(1,3/\\delta)" in ja
assert len(table("data/gap190.tsv")) == 393
assert "All 51 221 121 393" in read("results/profiles194.log")
assert read("results/inverse194.log").splitlines()[-1]=="46548"
assert "all 41405 selected entries" in read("results/minors.log")
assert "Remaining after both tests 33090 groups 340" in read("results/bounds.log")
assert "33090" in tex and "33,090" in ja
assert len(table("data/remaining193.tsv"))==37130
assert digest(base/"data/remaining193.tsv")=="6d807e77ff97826a62199c7d3e80c0c808c492c78217868e30865212ea9e3746"
assert len(table("data/remaining194.tsv"))==33090
assert len(read("data/ranks194.tsv").splitlines())==845
for filename, phrase in [("bounds","Threshold states 139099"),("chains194","Sharp families 3240 steps 51120"),
                         ("mixed_bound","46548 nonzero terms"),("expand","cutoff: 6612"),("groupcheck","conductor identities 68")]:
    assert phrase in read("results/"+filename+".log")
print("Metadata, 76 bilingual displays, counts and table input verified.")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==32
        assert [e[2] for e in pdf.get_toc()]==[2, 3, 6, 10, 16, 18, 24]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25783921"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==7
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25783921"]),
            "https://orcid.org/0009-0003-9273-9813",url}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.194" in v and "PREPRINT" in v and
                   "31 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        assert dense(abstract.replace('4n cubed over 27','4n3/27').replace('33090','33,090')) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,8))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert '33090' in pages[16] and '37130' in pages[16]
        assert '46,548' in pages[22] and url in dense(pages[-1])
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
main=base/"GST_v3.194_EN.pdf"
rawhash="e7a52f706fec9f152889124efbf9e4898164a5a0fee271acc6f19b7408941406"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="05bd7655fd5ebd63ebfe70e354167faaec6dd550ef952a5bf219e3d08db22ede"
orig=inspect(main)
print("32 pages, 76 equation numbers, parentheses and 7 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 32 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
