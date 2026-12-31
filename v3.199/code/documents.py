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
assert head == """Version: v3.199
Publication date: 2026-12-31
Resource type: Preprint
DOI: 10.5281/zenodo.25788243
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
literal=snippet.replace("$","").replace(r"\lfloor n/(e-1)\rfloor","floor(n/(e-1))")
literal=literal.replace("T^{-h}","T^(-h)").replace("2,175,135","2175135")
assert dense(literal.replace(r"\ge",">=").replace(r"\le","<="))==dense(abstract)
refs=bib.splitlines()
dois=['10.5281/zenodo.25788211', '10.5281/zenodo.25757846', '10.5281/zenodo.25784011', '10.5281/zenodo.25783939', '10.5281/zenodo.25778047', '10.5281/zenodo.25778068', '10.5281/zenodo.25757866', '10.5281/zenodo.25757920']
assert len(refs)==8
for i,(r,d) in enumerate(zip(refs,dois,strict=True),1):
    assert r in ja and f"[{i}," in tex and f"[{i}," in ja
    assert r.startswith(f"{i}. Okino, K. (2026). ") and r.endswith("DOI "+d)
    assert r[3:].rsplit(" DOI ",1)[0] in tex and r"\bref{"+d+"}" in tex
assert title in ja and "PREPRINT" in tex and "\u78ba\u5b9a\u7248" in ja
for env,jp,count in [("theorem","\u5b9a\u7406",4),("proposition","\u547d\u984c",1)]:
    assert tex.count(r"\begin{"+env+"}")==count
    assert all("**"+jp+str(n)+"**" in ja for n in range(1,count+1))
assert tex.count(r"\sect{")==5
eq=run_path(str(base/"code"/"integrity199.py"))["equations"](tex,ja)
numbers=[str(i) for i in range(1,56)]
assert len(ja.splitlines())==766 and len(tex.splitlines())==972
assert '12 checks' in readme and '44 files' in readme
for phrase in ["2,175,135","11,826","27,814,752","36,608","566092800000","3,229","1,275","1,406,536","38,502","2,174,700"]:
    assert phrase in tex and phrase in ja,phrase
assert ja.splitlines()[2].startswith("\u78ba\u5b9a\u7248\uff5c2026-12-31")
assert "124 weight" in tex and "124 \u91cd\u307f" in ja
assert "124 484 22" in read("results/pure199.log")
assert "Evaluation at 144 points modulo 1009 confirmed full row rank: 1275 cases, 36608 rows." in read("results/independence199.log")
assert "144 points" in tex and "144 \u70b9" in ja
assert "python -B code/replay.py --full --archive ../GST_v3.199_distribution.zip" in readme
assert "27814752" in read("results/sample199.log")
assert all("2175135" in read("results/"+k+"199.log") for k in ['first','second','screen'])
assert '3229' in read('results/depth199.log')
assert '36608' in read('results/independence199.log')
assert '15127' in read('results/moments199.log')
from math import isqrt
assert all(1000000007 % i for i in range(2,isqrt(1000000007)+1))
masks=Counter()
for i,expected in enumerate([550000,550000,550000,525135]):
    with (base/'data'/f'eleven{i}.tsv').open('rb') as f:
        for j,line in enumerate(f,1):
            mask=int(line.split()[7])
            assert mask.bit_count()==42 and mask>>56==0
            masks[mask]+=1
        assert j==expected
assert masks=={4398046511103:2171966,7696581394431:1526,8787503087615:1268,16492666028031:327,15942918602751:20,33535096258559:15,17579301142527:13}
print("Metadata, 55 bilingual displays, row masks, counts and table inputs verified.")
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==23
        assert [e[2] for e in pdf.get_toc()]==[2, 4, 7, 13, 17]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25788243"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==11
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25788243"]),
            "https://orcid.org/0009-0003-9273-9813",url}
        pages=[p.get_text() for p in pdf]
        raw="\n".join(pages)
        assert all("v3.199" in v and "PREPRINT" in v and
                   "31 December 2026" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        rendered=abstract.replace("T^(-h)","T−h").replace("<=","≤").replace(">=","≥").replace("2175135","2,175,135").replace("-","−")
        rendered=rendered.replace("floor(n/(e−1))","⌊n/(e−1)⌋")
        assert dense(rendered) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,5))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert "2,174,700" in pages[14] and "27,814,752" in pages[22]
        assert "566092800000" in pages[21] and url in dense(pages[-1])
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
main=base/"GST_v3.199_EN.pdf"
rawhash="0a79620ba6554753fcd9b82586d52a9a72e32053acd007a86c8bf05acc717e20"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="9e2bdbbcdcc521ebb03bd2fbd19816fbafc2c03799a0604aed1f19d0af37b1fd"
orig=inspect(main)
print("23 pages, 55 equation numbers, parentheses and 11 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 23 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
