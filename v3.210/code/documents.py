"""Cross-check the two sources, registration text, PDF and exact computations."""
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
replay = run_path(str(BASE / "code/replay.py"))
inventory, snapshot = replay["inventory"], replay["snapshot"]
PDF = replay["PDF"]

import argparse
from hashlib import sha256
from math import gcd, comb
import re
import unicodedata

# BEGIN RELEASE DATA
TITLE = 'Generative Structural Theory v3.210 — Length Filtrations and Sign Changes at Mixed Gaps'
PAGES = 29
BOOKMARKS = [2, 6, 10, 14, 17, 22, 25, 28]
EQUATIONS = 49
EQUATION_HASH = 'b76b777ef3d861354560a12f9625f55709b0365492ada6df061d8234e54c7ccd'
RAW_HASH = 'b7b84389608868fe3e26140b1f9fda4a220eafa39d93c96e355a5131737254fd'
PDF_HASH = '4470cb2d60a9e7deba4f9c3894c837a03f0166ae77750afa089b042953e3f95b'
SOURCES = {'paper.tex': '47330ff3108e7946ef686679d7ac4026ea69c509e910ad357d1a8cd7cf6df944', 'PROOF_ja.md': '94530b536dcec3628fb1dd8dd8a8ed6e82556166801372f8148e8cd299b77355', 'ZENODO.md': '2e0b44c53c88f42f1e6e6650a17d4e0ef50eb1822284e8dca57cd6e1e054cc99'}
LOGS = {'layers210': 'd1cf36489cf54517a2b5f243ca1a39bb18f9ef5cceafd442b65ddb2ccf41fe95', 'plane210': 'fb3b64fb8fe9ce80e348b8edb44e5da519a373518bc3a888e088a793ffaa9660', 'direct210': '51982d3d94bcd39981852dbe1f8752a1517d67f274417b25400f3424c8320f7d', 'series210': 'dcc213094a7618c5fec839d5fbc866a3258f8d4f983e3c5e9c9be01e45082274', 'small210': '689a23fd09b18404d8be88b8c852fb61d83b5f1e310d89a18e77ca5143b9b525', 'other210': '0a7b8b35d34d9168f6d5675855d95493eaf45c934debb42817a573fcfeb7e2fa', 'binomial210': 'b8c302be56b4f4f05ccccc25c52a8957068242d0635742039f53ebc6f05b6a17'}
# END RELEASE DATA

DOI = "10.5281/zenodo.25836879"
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
COMMAND = "python -B code/replay.py --full"
STUDIES = ('layers210', 'plane210', 'direct210', 'series210', 'small210', 'other210', 'binomial210')
EN = re.compile(r"\\begin\{equation\}(.*?)\\end\{equation\}", re.S)
JA = re.compile(r"\$\$(.*?)\\tag\{(\d+)\}\s*\$\$", re.S)
HEADER = f"""Version: v3.210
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


def compact(s):
    return "".join(s.split())


def normalized(blocks):
    return "\n".join(compact(x) for x in blocks).encode("utf8")


def equations(tex, ja):
    en = EN.findall(tex)
    jp = JA.findall(ja)
    assert len(en) == EQUATIONS > 0 and ja.count("$$") == 2 * EQUATIONS
    assert [k for _, k in jp] == [str(i) for i in range(1, EQUATIONS+1)]
    assert all(compact(v) for v in en)
    data = normalized(en)
    assert data == normalized(v for v, _ in jp), "Numbered equations disagree"
    assert digest(data) == EQUATION_HASH, "Numbered equation digest mismatch"
    assert tex.count(r"\begin{theorem}") == tex.count(r"\end{theorem}") == 3
    for term in (r"A\begin{pmatrix}1&0&0\\0&N&-(c-N)/(N+1)\\0&0&1\end{pmatrix}",
                 r"NA^3",r"aw u_w+\sum_{i=2}^a\big(a(w-i)-ji\big)X_i u_{w-i}=0",
                 r"\bigoplus_{i=2}^a X_i V_{w-i}",r"X_i T_j b-X_j T_i b",r"m=X_j T_i v"):
        assert compact(term) in compact(tex) and compact(term) in compact(ja)


def characters(s):
    return compact(unicodedata.normalize("NFKC", s).replace("\u2212", "-"))


def metadata(tex, ja, readme, meta):
    assert re.findall(r"^## (.*)$", meta, re.M) == [
        "Title", "Description", "Keywords", "References"]
    header, title, description, keywords, bibliography = re.split(
        r"\n\n## [^\n]+\n\n", meta.strip())
    assert header == HEADER and title == TITLE
    assert description.endswith("\n\n" + REPOSITORY)
    abstract = description[:-(len(REPOSITORY)+2)]
    assert abstract.strip() and REPO not in abstract and "," in keywords
    assert TITLE in tex and TITLE in readme
    assert all(DOI in part for part in (tex, ja, readme))
    assert COMMAND in readme and COMMAND in tex
    assert "GST_v3.210_distribution.zip" in readme
    assert RAW_HASH in readme and PDF_HASH in readme
    assert keywords in tex
    for term in ("64709","13316", "1009", "413", "binomial210.py"):
        assert term in tex and term in ja
    for term in ("11k+1 <= 17M", "length greater than p", "For M > 2p", "direct binomial expansion"):
        assert term in description
    for term in ("26 archive members", "covers 25 files", "reproduce nine transcripts"):
        assert term in readme
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert len(refs) == 2
    urls = {REPO, "https://orcid.org/" + ORCID, "https://doi.org/" + DOI}
    for i, ref in enumerate(refs, 1):
        assert ref.startswith(f"{i}. ")
        label, doi = ref.rsplit(" DOI ", 1)
        assert re.fullmatch(r"10\.5281/zenodo\.\d+", doi)
        assert doi in tex and doi in ja
        assert label.split(". ", 1)[1] in tex and ref in ja
        urls.add("https://doi.org/" + doi)
    assert len(urls) == 5
    for name, contents in zip(("paper.tex","PROOF_ja.md","ZENODO.md"), (tex,ja,meta)):
        assert digest(contents.encode()) == SOURCES[name], name + " digest mismatch"
    return keywords, refs, urls


def transcripts(read):
    for name in STUDIES:
        assert digest(read("results/"+name+".log").encode()) == LOGS[name], name


def table(tex, ja, read, text=None):
    # Table (46) is read directly from the two sources and the PDF.
    en = compact(EN.findall(tex)[45])
    jp = compact(JA.findall(ja)[45][0])
    rows = read("results/small210.log").splitlines()
    for i in range(9):
        vals = rows[4*i].split()[12:]
        expected = vals[:8] + vals[-2:]
        key = "&".join(expected)
        assert key + (r"\\" if i < 8 else r"\end{array}") in en
        assert en == jp
        if text is not None:
            assert "".join(expected) in characters(text)


def coverage(read):
    def lines(name):
        return read("results/"+name+"210.log").splitlines()
    a,b = lines("small"), lines("other")
    extra = lines("binomial")
    assert len(extra) == 12 and extra[0].endswith("modulo 1009")
    certs = [list(map(int,line.split())) for line in extra[2:-1]]
    assert len(certs) == 9
    assert [sum(c) for c in list(zip(*certs))[4:]] == [413,21946,5973,38170,138]
    assert extra[-1] == "Series, coefficients, total length 9 413 21946"
    assert len(a)==37 and len(b)==12
    cases = [(4,15,7), (4,16,7), (5,10,9), (5,11,9), (6,9,11),
             (6,11,10), (7,8,13), (8,9,14), (8,10,13)]
    totals = [0]*6
    for j, case in enumerate(cases):
        p,H,M,q,L,n,top,s,lo,hi,w,t = map(int,a[4*j].split()[12:])
        assert (p,H,M)==case and gcd(M,H)==1 and M<2*p
        assert q==(M-p-1)*H-2*M>max(M,H)
        C,Q,D = [list(map(int,r.split()[1:])) for r in a[4*j+1:4*j+4]]
        assert min(C+Q)>=0 and sum(C)==L and sum(Q)==n and len(Q)==top+1
        assert sum(D)==s==n-2*comb(H+p-2,p-1)
        assert len(D)==(M-1)*(H-1)-2*q-3 and D[-1]==1
        neg = [i for i,d in enumerate(D) if d<0]
        pos = [i for i,d in enumerate(D) if d>0]
        assert (neg[0],neg[-1],pos[0],D[w])==(lo,hi,w,t)
        assert lo==2*M+2 and D[lo]==-1 and hi<w
        assert w==4*p+2*(2*p-M)+3-int(case==(8,9,14))
        assert len(C)-1<=(M-1)*(H-1)-4*p-8
        dims=[len(C),len(Q),len(D)]
        row=list(map(int,b[j+2].split()))
        assert row==[p,H,M,q,row[4],L]+dims
        assert len(C)==2*row[4]+1 and C[-1]==1
        cert = certs[j]
        assert cert[:6] == [p,H,M,q,len(C),L]
        assert cert[-1] == 2*(min(M,H)-1) and min(cert[6:8])>0
        totals=[x+y for x,y in zip(totals,[L,n,s]+dims)]
    assert totals==[21946,68544,14358,413,521,499]
    pl=lines("plane")
    rows=[list(map(int,s.split())) for s in pl[2:8]]
    assert [r[0] for r in rows]==list(range(5,11))
    assert all(r[4]==r[5]+r[6] for r in rows)
    assert [sum(c) for c in list(zip(*rows))[1:]]==[396,234,22909,7867,1479,6388]
    grids = [list(map(int,s.split())) for s in pl[10:-1]]
    assert len(grids)==23
    for j,(p,H,M,k,A,Y,S,Z,U,i,b,e) in enumerate(grids):
        assert i==Y+S-U and e==i-b and Z<=i<=min(Y,S)
        if j<15:
            assert M>2*p and i==b==Z
            if j<5:
                assert 11*k+1<=17*M and k>M+2*p+6
            else:
                assert k in (M+2*p+5,M+2*p+6)
        else:
            assert M<=2*p and U==A
            assert e==([0,1,1,3] if M==2*p else [0,0,2,3])[k-4*p-4]
    assert grids[16]==[4,9,8,21,110,109,65,63,110,64,63,1]
    direct=lines("direct")[1:-1]
    assert len(direct)==30
    assert [sum(int(r.split()[i]) for r in direct) for i in (-3,-2,-1)]==[148,1036,6464]
    keys={tuple(r.split()[:3]) for r in direct}
    profiles=lines("layers")[:-1]
    assert len(keys)==len(profiles)==13 and keys=={tuple(r.split()[:3]) for r in profiles}
    assert "triples 890 coefficients 51872" in lines("series")[10]
    for p,H,old,new in [(3,15,38,32),(4,11,35,31),(5,9,34,32),(10,12,99,80),
                         (100,10,799,650),(1000,100,97999,64708)]:
        B = max(H,6)
        assert old == p*(B-2)-1 and new == min(old-2,(11*p*B+16)//17+2)
    added = [M for M in range(new,old) if M>2*p and gcd(M,H)==1
             and (M-p-1)*H-2*M > max(M,H)]
    assert len(added)==13316 and added[0]==64709


def printed_command(page):
    # Preserve code points and require both hyphens.
    lines = [v.strip() for v in page.splitlines() if "replay.py" in v]
    assert lines == [COMMAND], ("Unexpected command", lines)


def inspect(path, meta):
    import pymupdf as fitz
    keys, refs, urls = meta
    with fitz.open(path) as doc:
        assert len(doc) == PAGES, len(doc)
        assert doc.metadata["title"] == TITLE and doc.metadata["keywords"] == keys
        assert doc.metadata["author"] == "Koji Okino"
        assert doc.metadata["subject"] == "DOI " + DOI
        links = [(p.number, x["uri"], tuple(x["from"]))
                 for p in doc for x in p.get_links() if "uri" in x]
        assert {x[1] for x in links} == urls, links
        texts = [p.get_text() for p in doc]
        assert all("v3.210" in v and "PREPRINT" in v and
                   "2 January 2027" in v for v in texts)
        assert [a[2] for a in doc.get_toc()] == BOOKMARKS and BOOKMARKS
        printed_command("\n".join(texts))
        first = characters(texts[0])
        assert characters(keys) in first
        assert characters(TITLE.split(" \u2014 ")[1]) in first
        combined = characters("\n".join(texts))
        assert all(characters(r.rsplit(" ",1)[1]) in combined for r in refs)
        assert REPO in combined
        for v in texts:
            assert "\ufffd" not in v and all(ord(c)>=32 or c=="\n" for c in v)
        numbers = []
        for page in doc:
            words = page.get_text("words")
            for i,z in enumerate(words):
                if z[0] > 480 and (z[7] == 0 or z[0] - words[i-1][2] > 5):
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
    coverage(read)
    table(tex, ja, read)
    print("Two sources, registration metadata, three theorems and seven study logs OK.")
    print("396 slices, 23 grid ranks, 13 determinant profiles, 30 direct tests and 890 series tests OK.")
    print("Nine full series and 1433 coefficients in two modular checks OK.")
    print("Direct expansion modulo 1009 confirms 413 coefficients and total length 21946.")
    print("Six threshold pairs and 13316 additional admissible integers OK.")
    path = BASE / PDF
    assert list(BASE.rglob("*.pdf")) == [path] and digest(path.read_bytes()) == PDF_HASH
    original = inspect(path, meta)
    table(tex, ja, read, original[2][24])
    print("All nine rows in (46) agree in the sources, transcript and rendered PDF.")
    print(f"{PAGES} pages, {EQUATIONS} equations and {len(original[0])} external links OK.")
    print("Replay command verified with two ASCII hyphens.")
    for path in args.builds:
        assert inspect(path, meta) == original, "Text, links, bookmarks or RGB differ: " + str(path)
        print(f"All {PAGES} pages agree in links, bookmarks, text and RGB at 100 and 200 dpi.")
        if args.strict:
            assert digest(path.read_bytes()) == RAW_HASH, (
                "Fresh build bytes differ from the reference build. See README.md for --strict.")
            print("Original build hash verified.")


if __name__ == "__main__":
    main()
