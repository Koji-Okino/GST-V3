"""Source, metadata and PDF comparisons. Supply fresh TeX builds as arguments."""
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
run_path(str(BASE / "code/limit.py"))

import argparse
from hashlib import sha256
from math import comb, gcd
import re
import unicodedata

PAGES = 23
EQUATIONS = 50
LINKS = 6
TITLE = "Generative Structural Theory v3.203 — Penultimate Differentiation at Mixed Gaps and a Determinant for Stable Sets"
RAW_HASH = "f23c9a9e74bb817df6609f0dda190a556b6bc6a801d524419eb226b5de433568"
PDF_HASH = "de68f86f61dc30bb03e1144a86c7b43f3205d2566485be8c2d7f0f1aee5a3de8"
EQUATION_HASH = "76b35d3ee5dfc4fc0a2f6a6cb59bc7c489d7fad13d4a1f3663e8815d0c90853c"

PDF = "GST_v3.203_EN.pdf"
DOI = "10.5281/zenodo.25820714"
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
MANIFEST = "SHA256SUMS.txt"
STUDIES = ("minors203", "grid203", "jet203", "laurent203", "torus203")
SCRIPTS = STUDIES + ("documents", "tamper203")
EN = re.compile(r"\\begin\{equation\}(.*?)\\end\{equation\}", re.S)
JA = re.compile(r"\$\$(.*?)\\tag\{(\d+)\}\s*\$\$", re.S)
HEADER = f"""Version: v3.203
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
    names.update("code/" + x + ".py" for x in SCRIPTS + ("replay", "limit"))
    names.update("results/" + x + ".log" for x in SCRIPTS)
    assert len(files) == 22 and set(files) == names, sorted(set(files) ^ names)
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
    assert tex.count(r"\begin{theorem}") == 5
    assert all(("\u5b9a\u7406"+str(i)+"\u3000") in ja for i in range(1,6))
    assert tex.count(r"\sect{") == len(re.findall("^## [1-6]\uff0e",ja,re.M)) == 6
    assert r"\eta(-x^3+x^7+x^8)" in compact(en[6])
    assert "677936" in en[28] and "172600" in en[28]
    assert "35530-30033=5497" in compact(en[46])
    assert r"(M-1)\binom{H+1}{2}" in compact(en[47])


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
    assert "S = {4}" in abstract and "nonnegative correction" in abstract
    assert "Preprint" in readme and "GST_v3.203_distribution.zip" in readme
    assert "final v3.203 preprint" in readme and "CC BY 4.0" in readme
    assert "S=\\{4\\}" in tex and "S=\\{4\\}" in ja
    assert RAW_HASH in readme and PDF_HASH in readme
    assert keywords in tex
    snippet = tex.split(r"\subhead{Abstract}", 1)[1].split(r"\subhead{Keywords}", 1)[0]
    literal = snippet.replace("$", "").replace(r"\ge", ">=").replace(r"\le", "<=")
    literal = literal.replace(r"\{", "{").replace(r"\}", "}")
    assert characters(literal) == characters(abstract), "Abstract mismatch"
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert len(refs)==3 and refs[2].endswith("DOI 10.5281/zenodo.25757846")
    assert refs[0].endswith("DOI 10.5281/zenodo.25816289")
    assert refs[1].endswith("DOI 10.5281/zenodo.25816223")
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
    def lines(study):
        return read("results/" + study + ".log").splitlines()

    assert lines("minors203") == [
        "Exact polynomial 8 7 209", "Exact polynomial 9 8 396",
        "Exact polynomial 10 12 838", "Exact polynomial 11 13 1377",
        "Exact polynomial 12 16 2112"]
    counts = [comb(k*n+2,2) for k,n in enumerate((7,8,12,13,16),8)]
    assert sum(counts) == 40896
    assert lines("grid203") == [
        "Triangular grids "+" ".join(map(str,counts))+" total 40896",
        "Exceptional degrees 7 8 full rank 16 last row 17 residue 677936",
        "Exceptional degrees 8 7 full rank 16 last row 17 residue 172600"]
    assert lines("jet203") == [
        "Cusp identities H4 H5 H6, two pure H4 factors and both differences OK",
        "Centered lift at weight M+3 OK", "Normalized three-term recurrence OK",
        "Pure jets M,H in 4..16, all L in 1..M+1: pairs quotients weights 96 1047 26421"]
    rows = lines("laurent203")
    first_index = rows.index("Exploratory first derivative: M H q dim_B dim_Q1 then Q1 from weight 0")
    extra, rows = rows[first_index+1:], rows[:first_index]
    assert extra[-1] == "Exploratory first derivative cases and output weights 19 442"
    assert rows[-3:] == [
        "Pairs, cases, shapes, three-branch shapes 12 34 22 3",
        "Source weights, output weights 633 599",
        "All-tail cases, output weights 5 71"]
    cases = {}
    test = {}
    total = small = 0
    for row in rows[1:-3]:
        args, x, h, g, q = re.split(r" [EHGQ] ",row)
        e,m,i,j,v = key = tuple(map(int,args.split()))
        assert e<m<v==e*m-(i+1)*e-(j+1)*m and gcd(e,m)==1 and i+j>=3
        E,H,G,Q = (list(map(int,b.split())) for b in (x,h,g,q))
        assert len(E)==len(G)==len(H)+1==len(Q)+1
        assert [a-b-c for a,b,c in zip(E[1:],G[1:],H,strict=True)]==Q
        assert min(Q)==0 and Q[:3]==[0,0,0]
        ds=([e] if i>=2 else []) + ([m] if j>=2 else [])
        assert sum(Q)==2*sum(ds)-2*len(ds)+1
        top=max(k for k,t in enumerate(Q) if t)
        assert top==max(ds)+2 and Q[top]==1+int(ds==[4])
        assert key not in cases
        cases[key]=Q[3:top+1]
        if i+j==3:
            H0=ds[0]
            M0=e+m-H0
            assert sum(E)==M0*H0+2+comb(H0,2)
            delta=M0*comb(H0,2)-H0**2
            assert sum(E)+delta==2+(M0-1)*comb(H0+1,2)
            test[e,m,i,j]=comb(e+m,e)//(e+m)-delta
        total+=len(Q)
        if (e-1)*(m-1)<=36:
            small+=len(Q)
    assert (len(cases),total,small)==(34,599,71)
    assert cases[4,13,2,1,14]==[1,2,2,2]
    assert cases[6,7,2,1,10]==[1,2,2,3,2,1]
    assert cases[6,7,1,2,9]==[1,2,2,3,2,2,1]
    assert cases[7,8,2,2,11]==[1,3,4,5,5,5,3,1]
    expected = {(e,m) if i==1 else (m,e) for e,m,i,j in test}
    assert len(expected) == len(extra)-1 == 19
    width = 0
    for line in extra[:-1]:
        M,H,q,dimB,dimQ,*vector = map(int,line.split())
        assert (M,H) in expected
        expected.remove((M,H))
        assert q == M*H-2*M-3*H > max(M,H)
        assert len(vector) == M+2*H and sum(vector) == dimQ == 2*H
        assert dimQ == dimB - 2 - (M-1)*comb(H+1,2)
        check = [0]*len(vector)
        for k in (6,8,10,12):
            check[k] += 1
        for k in range(H-2):
            check[7+k] += 1
            check[9+k] += 1
        assert vector == check
        width += len(vector)
    assert not expected and width == 442
    words = lines("torus203")
    assert words[:4]==[
        "F<=54 cases, orbits, stable 66 32919 21017",
        "F<=300 cases, one pair, several pairs, outside, max k 9197 7431 166 1600 2",
        "F<=128 gap posets, stable 921 15574949",
        "Direct determinant: M H i j D L"]
    assert len(words)==13 and words[-1]=="7 15 1 4 38 1881"
    for line in words[4:]:
        M,H,i,j,D,L=map(int,line.split())
        assert D==M*H-i*M-j*H and 0<L<comb(M+H,M)//(M+H)
        if i+j==3:
            assert L==test[M,H,i,j]
    assert "9 14 5 3 39 5497" in words and "7 8 2 2 26 156" in words


COMMAND = "python -B code/replay.py --full"


def printed_command(page):
    # Preserve code points: no whitespace folding or dash normalization.
    lines = [v.strip() for v in page.splitlines() if "replay.py" in v]
    assert lines == [COMMAND], ("Unexpected command on page 23", lines)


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
        assert all("v3.203" in v and "PREPRINT" in v and
                   "1 January 2027" in v and v.split()[-2:] == ["/",str(i)]
                   for i,v in enumerate(texts,1))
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
    print("Numbered equations, metadata and five study transcripts OK.")
    path = BASE / PDF
    assert list(BASE.rglob("*.pdf")) == [path] and digest(path.read_bytes()) == PDF_HASH
    original = inspect(path, meta)
    print(f"{PAGES} pages, {EQUATIONS} equation numbers and {LINKS} external links OK.")
    print("Page 23 command verified with two ASCII hyphens.")
    for path in args.builds:
        assert inspect(path, meta) == original, "Text, links, bookmarks or RGB differ: " + str(path)
        print(f"All {PAGES} pages agree in links, bookmarks, text and RGB at 100 and 200 dpi.")
        if args.strict:
            assert digest(path.read_bytes()) == RAW_HASH, (
                "Fresh build bytes differ from the reference build. See README.md for --strict.")
            print("Original build hash verified.")


if __name__ == "__main__":
    main()
