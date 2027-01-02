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

PAGES = 25
EQUATIONS = 50
LINKS = 6
TITLE = 'Generative Structural Theory v3.208 — First Differentiation at Mixed Gaps: A Generic Formula and Two Rank Tests'
RAW_HASH = '47554e6b62b3574b2cfca94045890273cb5f660dbda762b327595d204f7cbdc8'
PDF_HASH = 'd4be3df6b05ef0598be3d138285777d61ed8589a3c9d56736a9cac5ffdb29091'
EQUATION_HASH = '242949753ad58ae4dff70c4931b6854adc805521145a43b89600728978d19dab'

PDF = "GST_v3.208_EN.pdf"
DOI = "10.5281/zenodo.25836817"
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
MANIFEST = "SHA256SUMS.txt"
STUDIES = ('cubic208', 'higher208', 'generic208', 'cut208', 'products208', 'finite208', 'series208', 'small208')
SCRIPTS = STUDIES + ("documents", "tamper208")
EN = re.compile(r"\\begin\{equation\}(.*?)\\end\{equation\}", re.S)
JA = re.compile(r"\$\$(.*?)\\tag\{(\d+)\}\s*\$\$", re.S)
HEADER = f"""Version: v3.208
Publication date: 2027-01-02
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
    names.update("code/" + x + ".py" for x in SCRIPTS + ("replay", "limit", "determinants", "direct208"))
    names.update("results/" + x + ".log" for x in SCRIPTS)
    assert len(files) == 30 and set(files) == names, sorted(set(files) ^ names)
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
    assert tex.count(r"\begin{theorem}") == 5 and tex.count(r"\begin{lemma}") == 1
    assert all(("\u5b9a\u7406"+str(i)+"\n") in ja for i in range(1,6))
    assert tex.count(r"\sect{") == len(re.findall("^## [1-7]\uff0e",ja,re.M)) == 7


def tables(eq,read):
    def rows(i):
        s=compact(eq[i-1]).split(r"\hline")[1].split(r"\end{array}")[0]
        return [r.split('&') for r in s.split(r"\\")]
    pairs=[(3,7),(3,8),(4,5),(4,6),(5,5)]
    data=[v.split() for name in ('cubic208','higher208')
          for v in read('results/'+name+'.log').splitlines()[1:]]
    assert len(data)==len(rows(46))==10 and len(rows(42))==5
    assert sum(int(d[11]) for d in data)==154
    for i,(p,h) in enumerate(pairs):
        k0=p*max(h,6)+2
        beta=comb(h+p-2,p)
        assert list(map(int,rows(42)[i]))==[p,h,k0,beta,2*comb(h+p-2,p-1),
                                         max(6*p,(p-1)*h+6),p if h==6 else 1]
        for j in range(2):
            d=data[2*i+j]
            q,h0,k,b,g,u,v,m,deg,rev,B,t=map(int,d[:12])
            assert (q,h0,k,b)==(p,h,k0+j,beta)
            assert g==u+v+m and rev<=deg<=g
            assert t==sum(gcd(M,h)==1 and (M-p-1)*h-2*M>max(M,h)
                          for M in range(2*p+1,B))
            assert d[12] in ('+','-') and re.fullmatch('[a-f0-9]{64}',d[15])
            assert all(len(set(w.split(',')))==b for w in d[13:15])
            assert rows(46)[2*i+j]==d[:3]+d[7:13]
    # Complete coverage of the two rational cutoffs, including every
    # nonzero nullity in (44) and the two modular checks.
    small = []
    for row in data:
        assert len(row)==24
        p,H,k,order,bound,content,factors,m,degree,rev,shift,size = map(int,row[:12])
        cap,nu = map(int,row[16:18])
        assert cap==2*p and 0<=nu<=3*order
        seen={}
        for token in row[18].split(','):
            assert re.fullmatch(r'[0-9]+/[0-9]+=[0-9]+', token)
            s,b,v=map(int,re.split('[/=]', token))
            assert 1<=s<=H and 1<=b<=cap and gcd(s,b)==1 and 1<=v<=order
            assert (s,b) not in seen
            seen[s,b]=v
        m6,delta,neval,ncoef = map(int,row[19:23])
        assert factors==nu+sum(seen.values())
        assert m6-m==delta==sum(v for (s,b),v in seen.items() if b>6)
        assert neval==bound+1 and ncoef==degree+1 and re.fullmatch('[a-f0-9]{64}',row[23])
        small.extend((p,H,M,k,order,order) for M in range(1,shift)
                     if gcd(M,H)==1 and (M-p-1)*H-2*M>max(M,H))
    assert [int(r[20]) for r in data]==[0,0,0,0,9,9,21,21,39,37]
    assert [int(r[19]) for r in data[4:]]==[57,58,144,150,202,201]
    assert [sum(int(r[i]) for r in data) for i in (20,21,22)]==[136,5734,5630]
    actual=[tuple(map(int,r.split())) for r in read('results/small208.log').splitlines()]
    assert len(actual)==len(set(actual))==154 and sorted(actual)==sorted(small)
    assert len({a[:3] for a in actual})==77
    finite=[list(map(int,r.split())) for r in read('results/finite208.log').splitlines()[1:]]
    assert len(finite)==34
    for h,line in enumerate(rows(50),7):
        block=[r for r in finite if r[1]==h]
        assert [r[0] for r in block]==[M for M in range(7,32) if gcd(M,h)==1
                                      and (M-4)*h-2*M>max(M,h)]
        assert list(map(int,line))==[h,len(block),sum(r[4] for r in block),sum(r[3] for r in block)]
        for M,_,q,d,c,*t in block:
            assert q==(M-4)*h-2*M and c==len(t)==M+3*h+1
            assert d==2*comb(h+3,3)+(M-4)*comb(h+2,3)
    assert len(read('results/products208.log').splitlines())==50
    assert len(read('results/series208.log').splitlines())==325
    gen=read('results/generic208.log').splitlines()[1:]
    assert len(gen)==8
    for r in gen:
        p,h,k,rho,b,d,roots,ri,ci,V=r.split()
        assert roots=='[]' and int(V.split(',')[0])>0 and len(V.split(','))==int(d)+1
        assert len(ri.split(','))==int(rho) and len(ci.split(','))==int(rho)+int(b)


def characters(s):
    # Handle math signs, text ligatures and discretionary spaces in PDF extraction.
    s = unicodedata.normalize("NFKC", s)
    return compact(s.replace("\u2212", "-").replace("\u2265", ">=").replace("\u2264", "<="))


def denominator_range(tex,ja,readme):
    for source in (tex,ja):
        assert source.count(r"1\le b\le 2p") == 1
        assert "9,9,21,21,39,37" in source and "57,58,144,150,202,201" in source
    assert "1 <= b <= 2p" in readme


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
    denominator_range(tex,ja,readme)
    assert COMMAND in readme and COMMAND in ja
    assert r"\verb|" + COMMAND + "|" in tex
    assert "The general formula for M > 2p remains open." in abstract
    assert "Final distribution" in readme and "GST_v3.208_distribution.zip" in readme
    assert digest(meta.encode()) == "e773c38bdffe07663cf329eca5013124ccaaa43e3a4363f0619c0251b0d268de"
    assert digest(tex.encode()) == "f643e91a3b7dde215a7576353ec413f46a6c85ee703f32922e3020fc7f772f48"
    assert digest(ja.encode()) == "f595cc7016eb1eafe6fbf66266d1ab65778631a060e89af91b1dccb4ddce48e3"
    assert RAW_HASH in readme and PDF_HASH in readme
    assert keywords in tex
    snippet = tex.split(r"\subhead{Abstract}", 1)[1].split(r"\subhead{Keywords}", 1)[0]
    literal = snippet.replace("$", "").replace(r"\ge", ">=").replace(r"\le", "<=")
    literal = literal.replace(r"\{", "{").replace(r"\}", "}")
    assert characters(literal) == characters(abstract), "Abstract mismatch"
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert len(refs)==3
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
        'cubic208': "d09046930ba43d0d04484769ab645eecc9bb9d121420d64621d56263d4f68223",
        'higher208': "eb7d57d9ce773bd29652147a196a1078c5d12ff5b4b60f6c81ef8f6a45a5f875",
        'generic208': "6f2281bc325782d49c8a0707f045ba48d790859ea225aa71a9d2f974c14f5792",
        'cut208': "e4f87572b404ab07751002c455a35d6375bba3ee91cff6dc9441789a3dcc8b2d",
        'products208': "967dcfc81bd90f22bea22db1c88803af3a113042b9553f37af8d8ec6650ff917",
        'finite208': "bfe376988f835cd610a0c555143e9b3a78abf7ee09157d9db396967e3f717c52",
        'series208': "77448afb1663deaecbf051a7fb6d066e9f920ae8779cfcff249953bc3b600cf9",
        'small208': '726ec79ddb8daf95f5dff7d52f459099949c00f456481b2f9dbfe153a317c159',
    }
    assert tuple(expected) == STUDIES
    for key,h in expected.items():
        assert digest(read("results/"+key+".log").encode("utf8"))==h


COMMAND = "python -B code/replay.py --full"


def printed_command(page):
    # Preserve code points: no whitespace folding or dash normalization.
    lines = [v.strip() for v in page.splitlines() if "replay.py" in v]
    assert lines == [COMMAND], ("Unexpected command on page 25", lines)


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
        assert all("v3.208" in v and "PREPRINT" in v and
                   "2 January 2027" in v and v.split()[-2:] == ["/",str(i)]
                   for i,v in enumerate(texts,1))
        assert [a[2] for a in doc.get_toc()]==[2,5,9,13,17,20,23]
        printed_command(texts[-1])
        assert '1<=s<=Hand1<=b<=2p' in characters(texts[20])
        assert '9,9,21,21,39,37' in characters(texts[20])
        assert '57,58,144,150,202,201' in characters(texts[20])
        assert 'DRAFT' not in ''.join(texts)
        first = characters(texts[0])
        assert characters(abstract.replace("M^d", "Md")) in first and characters(keys) in first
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
    tables(EN.findall(tex),read)
    tables([q[0] for q in JA.findall(ja)],read)
    print("Equations, both sources, metadata, tables 42/46/50 and eight study transcripts OK.")
    path = BASE / PDF
    assert list(BASE.rglob("*.pdf")) == [path] and digest(path.read_bytes()) == PDF_HASH
    original = inspect(path, meta)
    print(f"{PAGES} pages, {EQUATIONS} equation numbers and {LINKS} external links OK.")
    print("Table 46 verified for b <= 2p, 136 degrees, 5734 evaluations, 5630 coefficients and 154 ranks.")
    print("Page 25 command verified with two ASCII hyphens.")
    for path in args.builds:
        assert inspect(path, meta) == original, "Text, links, bookmarks or RGB differ: " + str(path)
        print(f"All {PAGES} pages agree in links, bookmarks, text and RGB at 100 and 200 dpi.")
        if args.strict:
            assert digest(path.read_bytes()) == RAW_HASH, (
                "Fresh build bytes differ from the reference build. See README.md for --strict.")
            print("Original build hash verified.")


if __name__ == "__main__":
    main()
