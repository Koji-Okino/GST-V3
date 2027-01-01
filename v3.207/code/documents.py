"""Source, metadata and PDF comparisons. Supply fresh TeX builds as arguments."""
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
run_path(str(BASE / "code/limit.py"))

import argparse
from hashlib import sha256
from math import gcd, comb
import re
import unicodedata

PAGES = 28
EQUATIONS = 48
LINKS = 8
TITLE = 'Generative Structural Theory v3.207 — Exact Loss for Non-Arf Semigroups and a Finite Test for First Differentiation'
RAW_HASH = '5c8a1d0ef544452ed10e1181b78ee6052f272a3f53b1019af95be3339b187563'
PDF_HASH = '223b3ae9f3ee7865945a45cece44f19093559cd2793d7c58027bac3a61f53868'
EQUATION_HASH = '7e2b6ab2b35e389eb09643f0836bac9eccfb2cf85adb9a78f08f09cefab6e7fc'

PDF = "GST_v3.207_EN.pdf"
DOI = "10.5281/zenodo.25830674"
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
MANIFEST = "SHA256SUMS.txt"
STUDIES = ('strip207', 'finite207', 'family207', 'ideal207', 'positive207', 'rectangles207',
           'minors207', 'cross207', 'inner207')
SCRIPTS = STUDIES + ("documents", "tamper207")
EN = re.compile(r"\\begin\{equation\}(.*?)\\end\{equation\}", re.S)
JA = re.compile(r"\$\$(.*?)\\tag\{(\d+)\}\s*\$\$", re.S)
HEADER = f"""Version: v3.207
Publication date: 2027-01-01
Resource type: Preprint
DOI: {DOI}
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: {ORCID}"""
REPOSITORY = ("Research materials, source code, and reproducibility resources "
              "are available through the GST-V3 GitHub repository:\n" + REPO)


def digest(data):
    return sha256(data).hexdigest()


def snapshot():
    return {p.relative_to(BASE).as_posix(): p.read_bytes()
            for p in BASE.rglob("*") if p.is_file()}


def inventory(files):
    names = {PDF, MANIFEST, "README.md", "ZENODO.md", "PROOF_ja.md", "paper.tex"}
    names.update("code/" + x + ".py" for x in SCRIPTS + ("replay", "limit", "base"))
    names.update("results/" + x + ".log" for x in SCRIPTS)
    assert len(files) == 31 and set(files) == names, sorted(set(files) ^ names)
    expected = "".join(digest(files[n]) + "  " + n + "\n"
                       for n in sorted(names) if n != MANIFEST)
    assert files[MANIFEST] == expected.encode("ascii"), "Manifest mismatch"


def compact(s):
    return "".join(s.split())


def normalized(blocks):
    return "\n".join(compact(x) for x in blocks).encode("utf8")


def equations(tex, ja):
    en = EN.findall(tex)
    jp = JA.findall(ja)
    assert len(en) == EQUATIONS and ja.count("$$") == 2 * EQUATIONS
    assert [k for _, k in jp] == [str(i) for i in range(1, EQUATIONS+1)]
    assert all(compact(v) for v in en)
    assert all(r"\[" not in part for part in (tex, ja))
    data = normalized(en)
    assert data == normalized(v for v, _ in jp), "Numbered equations disagree"
    assert digest(data) == EQUATION_HASH, "Numbered equation digest mismatch"
    assert tex.count(r"\begin{theorem}") == 4 and tex.count(r"\begin{lemma}") == 1
    assert all(("\u5b9a\u7406"+str(i)+"\n") in ja for i in range(1,5))
    assert tex.count(r"\sect{") == len(re.findall("^## [1-8]\uff0e",ja,re.M)) == 8


def tables(eq,read):
    def rows(i):
        s=compact(eq[i-1]).split(r"\hline")[1].split(r"\end{array}")[0]
        return [r.split('&') for r in s.split(r"\\")]
    strips=[line.split()[7:] for line in read('results/strip207.log').splitlines()]
    assert len(strips)==67
    for h,row in enumerate(rows(40),4):
        block=[r for r in strips if int(r[0])==h]
        assert [int(r[1]) for r in block]==list(range(23 if h==6 else 22))
        assert all(r[3]==r[4] and r[6]=='[]' for r in block)
        assert sum(int(r[5]) for r in block)==[637,1338,2893][h-4]
        assert row==[str(h)]+[r[3] for r in block[16:]]+([r'\text{--}'] if h!=6 else [])
    data=[[int(x) for x in r.split()] for r in read('results/finite207.log').splitlines() if r[0].isdigit()]
    assert len(data)==19 and sum(r[4] for r in data)==1027 and sum(r[3] for r in data)==64386
    for m,h,q,L,length,*v in data:
        assert (m-4)*h-2*m==q>max(m,h) and sum(v)==L
        assert len(v)==length==(m-1)*(h-1)-15 and v[-1]==1 and v[0]==1
    for h,row in enumerate(rows(41),4):
        group=[r for r in data if r[1]==h]
        assert [r[0] for r in group]==[m for m in range(6,4*h+4) if gcd(m,h)==1 and (m-4)*h-2*m>max(m,h)]
        assert row==[str(h),','.join(str(r[0]) for r in group),str(sum(r[4] for r in group)),str(sum(r[3] for r in group))]
    ranks=read('results/ideal207.log').splitlines()
    totals=[tuple(map(int,line.split()[-3:])) for line in ranks if line.startswith('rows')]
    assert len(totals)==5
    for i,row in enumerate(rows(20),1):
        U,lost,L=totals[i-1]
        assert row[:3]==list(map(str,[i,U,L])) and U==lost+L
        weights=[int(line.split()[-2]) for line in ranks if line.startswith("i j ") and
                 list(map(int,line.split()[-5:-3]))==[i,i+3]][:lost]
        assert weights==list(range(8*i+7,8*i+7+lost))
        assert row[3]=="x^{"+str(weights[0])+"}(1+x"+''.join("+x^"+str(j) for j in range(2,lost))+")"


def supplements(read):
    a = [r.split()[7:] for r in read("results/strip207.log").splitlines()]
    b = [r.split() for r in read("results/minors207.log").splitlines()[1:]]
    assert len(a) == len(b) == 67
    vac = count = 0
    for ref, row in zip(a,b,strict=True):
        assert len(row)==10 and row[:3]==[ref[0],ref[1],ref[4]]
        rank = int(row[2])
        if not rank:
            assert row[1]=="1" and row[3:]==["-","-","-","vacuous","-","-","-"]
            vac += 1
            continue
        assert int(row[3]) >= int(row[4]) >= int(row[5]) >= 0
        assert row[6]=="one-sign"
        for seq,lim in zip(row[7:9],(int(ref[2]),comb(int(row[0])+2,3))):
            ids=list(map(int,seq.split(",")))
            assert len(ids)==len(set(ids))==rank and min(ids)>=0 and max(ids)<lim
        vals=list(map(int,row[9].split(",")))
        assert len(vals)==int(row[5])+1
        assert all(c>0 for c in vals) or all(c<0 for c in vals)
        count += len(vals)
    assert (vac,count)==(3,2132)
    def rows(key):
        return [list(map(int,r.split())) for r in read("results/"+key+".log").splitlines()
                if r[0].isdigit()]
    cross = read("results/cross207.log").split("genus rows /")[0]
    selected = [list(map(int,r.split())) for r in cross.splitlines() if r[0].isdigit()]
    more = rows("rectangles207")
    assert selected == [[3]+r[:4] for r in rows("finite207")] + [r[:5] for r in more]
    assert len(more)==18 and sum(r[4] for r in more)==13366
    assert sum(r[5] for r in more)==786 and sum(len(r)-7 for r in more)==644
    assert all(sum(r[7:])==r[6] for r in more)
    inner = rows("inner207")
    assert len(inner)==9 and sum(len(r)-9 for r in inner)==117
    assert [r[:2] for r in inner] == [[p,h] for p in (2,3,4) for h in (4,5,6)]
    for p,h,m,A,D,k,x,w,y,*c in inner:
        assert gcd(m,h)==1 and m>=p*(h+1)+2 and (m-p-1)*h-2*m>max(m,h)
        assert A==comb(h+p-1,p) and D==x==y==sum(c)==comb(h+p-2,p)
        assert k==2*(3*p*(h-1)//2) and w==k+3
    assert read("results/cross207.log").endswith("non-Arf covered outside 18 10 8\n")


def characters(s):
    # Handle math signs, text ligatures and discretionary spaces in PDF extraction.
    s = unicodedata.normalize("NFKC", s)
    return compact(s.replace("\u2212", "-").replace("\u2265", ">=").replace("\u2264", "<="))


def metadata(tex, ja, readme, meta):
    assert re.findall(r"^## (.*)$", meta, re.M) == [
        "Title", "Description", "Keywords", "References"]
    split = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
    assert len(split) == 5
    header, title, description, keywords, bibliography = split
    assert header == HEADER and title == TITLE
    assert description.endswith("\n\n" + REPOSITORY)
    abstract = description[:-(len(REPOSITORY)+2)]
    assert abstract.strip() and REPO not in abstract and "," in keywords
    assert all(TITLE in part and DOI in part and REPO in part for part in (tex, ja, readme))
    assert "PREPRINT" in tex and "\u78ba\u5b9a\u7248" in ja
    assert COMMAND in readme and COMMAND in ja
    assert r"\verb|" + COMMAND + "|" in tex
    assert "The general series remains open." in abstract
    assert "Final distribution" in readme and "GST_v3.207_distribution.zip" in readme
    assert digest(meta.encode()) == "240ee3b50b9e31bd715906b88752674eb2fb88f583750ade5ff22dfdb6fd4c43"
    assert digest(tex.encode()) == "9f4ac5af1fc948f96544016949f40f263d84d7ae62c176d480007468a838c024"
    assert digest(ja.encode()) == "523f6c248eeabe8dd8362cafccdc0d5d59fbf43272dc7eb5c10f35cabc426ec4"
    assert RAW_HASH in readme and PDF_HASH in readme
    assert keywords in tex
    snippet = tex.split(r"\subhead{Abstract}", 1)[1].split(r"\subhead{Keywords}", 1)[0]
    literal = snippet.replace("$", "").replace(r"\ge", ">=").replace(r"\le", "<=")
    literal = literal.replace(r"\{", "{").replace(r"\}", "}")
    assert characters(literal) == characters(abstract), "Abstract mismatch"
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert len(refs)==5 and refs[4].endswith("https://doi.org/10.48550/arXiv.math/0201111")
    urls = {REPO, "https://orcid.org/" + ORCID, "https://doi.org/" + DOI}
    for i, ref in enumerate(refs, 1):
        prefix = f"{i}. "
        assert ref.startswith(prefix) and ref in ja
        assert f"[{i}," in tex or f"[{i}]" in tex
        body = ref[len(prefix):]
        if body.startswith("Okino, K."):
            label, doi = body.rsplit(" DOI ", 1)
            assert re.fullmatch(r"10\.5281/zenodo\.\d+", doi)
            assert compact(label) in compact(tex) and r"\bref{" + doi + "}" in tex
            urls.add("https://doi.org/" + doi)
        else:
            label, url = body.rsplit(" ", 1)
            assert url.startswith("https://doi.org/") and url in tex
            assert compact(label) in compact(tex)
            urls.add(url)
    return abstract, keywords, refs, urls


def transcripts(read):
    expected = {
        'strip207': '63994af933a7859e234efa5a5760ae3897b40511aaa7f80bc50b3757a415f753',
        'finite207': '54a7990c41877cd46d94599b67b650d43b8915ea4e49f2614cc3bd0f9c434cf8',
        'family207': '09221764dd3f3569f859fd5d956d8800436e359c9faddd99fd212be1035ea47e',
        'ideal207': '1daece6c340caa259465d978020b2f78fad4a7627f54178e2e8b31a8a0f2d9ef',
        'positive207': 'd52fe5f9df9e4e84019843264d902edb05fd8e5e36832d4da70054180f384c1f',
        'rectangles207': 'c589edb11e37183364ed58d863997f458c85ee9b8e98cfc1a514d030d7707161',
        'minors207': 'b7bf8043b41b739191bda3e23bb9d3aafec3cc62f72c2152fdbe920603a5e922',
        'cross207': 'c30792b3c6863e684ead3328f55b2ef8e91d5939e50c4ec8d17d911b1d9e3b5b',
        'inner207': 'e1007f4d5c67dbe4a19e1ba01e88f83ae64803568944b9ed0b01cf114cb7fc1e',
    }
    assert tuple(expected) == STUDIES
    for key,h in expected.items():
        assert digest(read("results/"+key+".log").encode("utf8"))==h


COMMAND = "python -B code/replay.py --full"


def printed_command(page):
    # Preserve code points: no whitespace folding or dash normalization.
    lines = [v.strip() for v in page.splitlines() if "replay.py" in v]
    assert lines == [COMMAND], ("Unexpected command on page 28", lines)


def inspect(path, meta):
    import pymupdf as fitz
    abstract, keys, refs, urls = meta
    with fitz.open(path) as doc:
        assert len(doc) == PAGES, len(doc)
        assert doc.metadata["title"] == TITLE and doc.metadata["keywords"] == keys
        assert doc.metadata["author"] == "Koji Okino"
        assert doc.metadata["subject"] == "DOI " + DOI
        links = [(p.number, x["uri"], tuple(x["from"]))
                 for p in doc for x in p.get_links() if "uri" in x]
        assert len(links) == LINKS and {x[1] for x in links} == urls, links
        texts = [p.get_text() for p in doc]
        assert all("v3.207" in v and "PREPRINT" in v and
                   "1 January 2027" in v and v.split()[-2:] == ["/",str(i)]
                   for i,v in enumerate(texts,1))
        assert [a[2] for a in doc.get_toc()]==[2,5,8,12,15,20,23,27]
        printed_command(texts[-1])
        first = characters(texts[0])
        assert characters(abstract) in first and characters(keys) in first
        assert characters(TITLE.split(" \u2014 ")[1]) in first
        combined = characters("\n".join(texts))
        assert all(characters(r.split(". ",1)[1]) in combined for r in refs)
        assert REPO in combined
        for v in texts:
            assert "\ufffd" not in v and all(ord(c)>=32 or c=="\n" for c in v)
            assert not re.search(r"[\x7f-\x9f\uff01-\uff60\uffe0-\uffe6]", v)
        assert all(78 < b[0] and b[2] < 519 for p in doc for b in p.get_text("blocks"))
        # Equation numbers occupy the right margin, isolated from the display.
        numbers = []
        for page in doc:
            words = page.get_text("words")
            for k,z in enumerate(words):
                if z[0] > 480 and (z[7] == 0 or z[0] - words[k-1][2] > 5):
                    if re.fullmatch(r"\(\d+\)", z[4]):
                        numbers.append(int(z[4][1:-1]))
        assert numbers == list(range(1,EQUATIONS+1)), numbers
        return (links, doc.get_toc(), texts,
                [[digest(p.get_pixmap(dpi=d).samples) for d in (100,200)] for p in doc])


def main():
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--strict", action="store_true", help="Also require matching build bytes.")
    parser.add_argument("builds", type=Path, nargs="*")
    args = parser.parse_args()
    if args.strict and not args.builds:
        parser.error("--strict requires a fresh build")
    def read(name):
        return (BASE / name).read_text(encoding="utf8")
    tex, ja = read("paper.tex"), read("PROOF_ja.md")
    equations(tex, ja)
    meta = metadata(tex, ja, read("README.md"), read("ZENODO.md"))
    transcripts(read)
    supplements(read)
    tables(EN.findall(tex),read)
    tables([q[0] for q in JA.findall(ja)],read)
    print("Equations, both sources, metadata, tables 20/40/41 and nine study transcripts OK.")
    path = BASE / PDF
    assert list(BASE.rglob("*.pdf")) == [path] and digest(path.read_bytes()) == PDF_HASH
    original = inspect(path, meta)
    print(f"{PAGES} pages, {EQUATIONS} equation numbers and {LINKS} external links OK.")
    print("Page 28 command verified with two ASCII hyphens.")
    for path in args.builds:
        assert inspect(path, meta) == original, "Text, links, bookmarks or RGB differ: " + str(path)
        print(f"All {PAGES} pages agree in links, bookmarks, text and RGB at 100 and 200 dpi.")
        if args.strict:
            assert digest(path.read_bytes()) == RAW_HASH, (
                "Fresh build bytes differ from the reference build. See README.md for --strict.")
            print("Original build hash verified.")


if __name__ == "__main__":
    main()
