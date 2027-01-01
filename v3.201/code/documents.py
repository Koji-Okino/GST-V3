# The Japanese headings below are matched by Unicode code point.
"""Distribution checks, with optional comparison against fresh TeX builds."""

from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import argparse, re
from hashlib import sha256
import pymupdf as fitz

base = Path(__file__).resolve().parents[1]


def read(name):
    return (base / name).read_text(encoding="utf8")


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def dense(s):
    return "".join(s.split())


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
assert head == """Version: v3.201
Publication date: 2027-01-01
Resource type: Preprint
DOI: 10.5281/zenodo.25816223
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
dois=["10.5281/zenodo.25788270","10.5281/zenodo.25788243"]
external="https://doi.org/10.48550/arXiv.1401.0173"
assert len(refs)==3 and refs[-1].endswith(external)
assert refs[-1] in ja and refs[-1][3:].split("https:")[0] in tex
assert "[3,Proposition2.15]" in dense(tex) and "[3, Proposition 2.15]" in ja
for i,(r,d) in enumerate(zip(refs[:2],dois,strict=True),1):
    assert r in ja and f"[{i}," in tex and f"[{i}," in ja
    assert r.startswith(f"{i}. Okino, K. (2027). ") and r.endswith("DOI "+d)
    assert r[3:].rsplit(" DOI ",1)[0] in tex and r"\bref{"+d+"}" in tex
assert title in ja and "PREPRINT" in tex and "\u78ba\u5b9a\u7248\uff5c2027-01-01" in ja
assert len(tex.splitlines())==1169 and len(ja.splitlines())==747
assert 'CC BY 4.0' in readme and 'GST_v3.201_distribution.zip' in readme
assert 'sympy==1.14.0' in readme and 'optional/components201.txt' in readme
cite='[2, Theorem 1 and Proposition 1]'
for part in (tex,ja):
    assert cite in part and '[2, Section 2]' not in part
    assert '19,31,35' in part and 'components201.py' in part
    assert r'(H-a_i)(a_i-a_{i+1})' in part
assert read('optional/components201.txt').splitlines()==[
    'M n primes basis rank length 4 2 3 11 19 19 OK',
    'M n primes basis rank length 4 3 4 10 31 31 OK',
    'M n primes basis rank length 4 4 5 9 35 35 OK']
core=run_path(str(base/"code/integrity201.py"))
core["equations"](tex,ja)
numbers=list(map(str,range(1,63)))
values=core["examples"](read)
core['check_text'](tex,values,'en')
core['check_text'](ja,values,'ja')
for part in (tex,ja):
    for item in ['6,120','1,584','1,000,003','1,979','6,398','3,849','38,178','277','346','337','425','123']:
        assert item in part.replace('{,}',',')
assert '6398 3849 10' in read('results/alternating201.log')
assert '119 1979 13 33 48' in read('results/small201.log')
assert '38178 367 183' in read('results/orbits201.log')
assert 'degrees 6120' in read('results/universal201.log')
assert '425 79 346 850' in read('results/depth201.log')

def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==28
        assert [e[2] for e in pdf.get_toc()]==[2,4,11,14,17,22,25]
        assert pdf.metadata["title"]==title and pdf.metadata["keywords"]==keys
        assert pdf.metadata["author"]=="Koji Okino"
        assert pdf.metadata["subject"]=="DOI 10.5281/zenodo.25816223"
        links=[(p.number,x["uri"],tuple(x["from"])) for p in pdf for x in p.get_links() if "uri" in x]
        assert len(links)==6
        assert {x[1] for x in links}=={
            *("https://doi.org/"+d for d in dois+["10.5281/zenodo.25816223"]),
            "https://orcid.org/0009-0003-9273-9813",url,external}
        pages=[p.get_text() for p in pdf]
        core['check_text'](pages[24],values,'en')
        assert dense(cite) in dense(pages[2])
        assert "19,31,35" in dense(pages[27]) and "components201.py" in pages[27]
        assert "DRAFT" not in "".join(pages)
        raw="\n".join(pages)
        assert all("v3.201" in v and "PREPRINT" in v and
                   "1 January 2027" in v and v.split()[-2:]==["/",str(i)]
                   for i,v in enumerate(pages,1))
        rendered=abstract.replace("<=","\u2264").replace(">=","\u2265").replace("-","\u2212").replace("inclusion\u2212exclusion","inclusion-exclusion")
        assert dense(rendered) in dense(pages[0]) and dense(keys) in dense(pages[0])
        assert dense(title.split(" \u2014 ")[1]) in dense(pages[0])
        assert all(f"Theorem{i}." in dense(raw) for i in range(1,4))
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert "python -B code/replay.py --full" in pages[-1].splitlines()
        assert "python -B code/replay.py --full" in ja
        assert "python -B code/border201.py --rational" in pages[26].splitlines()
        assert "python -B code/border201.py --rational" in ja
        assert "1,584" in pages[25] and "1,000,003" in pages[26]
        assert "Components of the universal ring" in pages[9]
        assert "A derivation of the multiplier presentation" in pages[17]
        assert not re.search(r'[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]',raw)
        assert url in dense(pages[-1]) and "38,178" in pages[25]
        assert raw.count("(")==raw.count(")")
        assert all(v.count("(")==v.count(")") for v in pages)
        assert "\ufffd" not in raw and all(ord(c)>=32 or c=="\n" for c in raw)
        assert not re.search(r"(?m)[A-Za-z]-[ \t]*$",raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text("blocks"))
        # A right-aligned prose reference follows an ordinary word space.
        # A wide display may share its text line with its tag.
        margin=[]
        for page in pdf:
            words=page.get_text('words')
            for i,z in enumerate(words):
                if z[0]>480 and (z[7]==0 or z[0]-words[i-1][2]>5):
                    margin.append(z[4])
        assert [u[1:-1] for u in margin if re.fullmatch(r'\(\d+\)',u)]==numbers
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest()
                      for d in (100,200)]) for p in pdf]


parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument("--strict",action="store_true")
parser.add_argument("builds",type=Path,nargs="*")
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error("--strict requires a fresh PDF build")
main=base/"GST_v3.201_EN.pdf"
rawhash="9bc21f3aa67a5b0d54c4684a3e211ed9268a53ae5f0106a0853da232a65d542f"
assert list(base.rglob("*.pdf"))==[main] and digest(main) in readme and rawhash in readme
assert digest(main)=="48dcbcbbd38d20d348dde3c47d7c21f0fb21d1099caa0b5d99acad84c9abe266"
orig=inspect(main)
print("Worked examples, nine common Q vectors, restriction ranks, metadata and verification totals OK.")
print("Preprint, boundary citation and optional transcript OK.")
print("28 pages, 62 equation numbers, parentheses and 6 external links OK")
for path in opt.builds:
    assert inspect(path)==orig, "Text, links or pixels differ: "+str(path)
    print("All 28 pages agree in links, text and RGB at 100 and 200 dpi.")
    if opt.strict:
        assert digest(path)==rawhash, "Build bytes differ although page text, links and RGB agree. See README.md for --strict."
        print("Original build hash verified.")
