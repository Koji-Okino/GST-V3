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

PAGES = 33
EQUATIONS = 56
LINKS = 5
TITLE = "Generative Structural Theory v3.202 \u2014 Higher Divisibility Conditions and Differentiation at Mixed Semigroup Gaps"
RAW_HASH = "221e3f0e07d1c67b2f7df0c7c53519962ea0de84e50eb6799dbc116ea9fdf80e"
PDF_HASH = "2b4945173a8c22df34649b2f3f0f1252b506a31606ebc82d37496fd035d11d70"
EQUATION_HASH = "5241db4575ac5f3d2d81b7cba38368a1d428c6a944f9d3855514120a741cd8d7"

PDF = "GST_v3.202_EN.pdf"
DOI = "10.5281/zenodo.25816289"
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
MANIFEST = "SHA256SUMS.txt"
STUDIES = ("minors202", "atom202", "mixed202", "radical202", "terminal202")
SCRIPTS = STUDIES + ("documents", "tamper202")
EN = re.compile(r"\\begin\{equation\}(.*?)\\end\{equation\}", re.S)
JA = re.compile(r"\$\$(.*?)\\tag\{(\d+)\}\s*\$\$", re.S)
HEADER = f"""Version: v3.202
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
    assert "1,0,1,1,2,2,3,2,4,2,3,1,1" in compact(en[40])
    assert r"Q_1(x)=x^4+x^6" in compact(en[41])
    assert tex.count(r"\begin{theorem}") == 6
    assert all(("\u5b9a\u7406"+str(i)+"\u3000") in ja for i in range(1,7))
    assert tex.count(r"\sect{") == len(re.findall("^## [1-8]\uff0e",ja,re.M)) == 8
    cols = ["0,4", "0,5", "0,2,3,6", "0,4,5,7", "0,2,3,4,5,8",
            "0,2,3,4,5,6,9", "0,2,3,4,5,6,7,10"]
    for k,ts in enumerate(cols,4):
        assert f"& {ts}" + r"\\" in tex and "| "+ts+" |" in ja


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
    assert "python -B code/replay.py --full" in readme
    assert "Preprint" in readme and "GST_v3.202_distribution.zip" in readme
    assert all("research draft" not in doc.lower() for doc in (tex,readme,ja,meta))
    assert "K[z,t]/(t^4)" in tex and "K[z,t]/(t^4)" in ja
    assert "3b(1-2b)/(1-a)" in tex and "3b(1-2b)/(1-a)" in ja
    assert RAW_HASH in readme and PDF_HASH in readme
    assert keywords in tex
    snippet = tex.split(r"\subhead{Abstract}", 1)[1].split(r"\subhead{Keywords}", 1)[0]
    literal = snippet.replace("$", "").replace(r"\ge", ">=").replace(r"\le", "<=")
    assert characters(literal) == characters(abstract), "Abstract mismatch"
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert len(refs)==2 and refs[1].endswith("DOI 10.5281/zenodo.25757846")
    assert refs and refs[0].endswith("DOI 10.5281/zenodo.25816223")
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
    atom = read("results/atom202.log").splitlines()
    assert atom.pop() == "Single atom (M,H,s,n)=(3,2,3,5): centered ideal gives Q[t]/(t^4)"
    assert atom[0] == "n s r h l matrix_weights length top C coefficients_from_zero"
    assert "5 3 3 2 1 5 4 3 C 1 1 1 1" in atom
    assert atom[-1] == "cases, matrix weights, coefficients 83 420 397"
    steps = lengths = 0
    assert len(atom[1:-1]) == 83
    for line in atom[1:-1]:
        head, series = line.split(" C ")
        n, s, r, h, l, count, length, top = map(int, head.split())
        values = list(map(int, series.split()))
        assert values[0] == values[-1] == 1 and min(values) >= 0
        assert top == len(values)-1 == (h-1)*(r+l-1)
        assert sum(values) == length
        assert h*length == comb(r+h-1, h-1)*comb(l+h-1, h-1)
        lengths += len(values)
        steps += count
    assert (steps, lengths) == (420, 397)

    mixed = read("results/mixed202.log").splitlines()
    assert mixed[-3:] == ["cases 66", "squares, higher 61 5",
                          "coefficients, direct weights, orbits, stable 2116 1133 32919 21017"]
    assert mixed[0] == "Genus checks: cases, orientations, shortcut failures, both fail 2491 4982 682 9"
    cases = mixed[3:-3]
    assert len(cases) == 132
    totals = []
    series, first = {}, []
    for a,b in zip(cases[::2], cases[1::2], strict=True):
        e, m, i, j, q, _, count, orbits, stable, top, last = map(int, a.split())
        assert e < m < q == e*m-e-m-i*e-j*m and gcd(e,m) == 1
        assert b.startswith("C ")
        values = list(map(int, b.split()[1:]))
        assert values[0] == values[-1] == last == 1 and min(values) >= 0
        assert len(values) == top + 1 and stable == sum(values)
        assert orbits * m == comb(e+m-1,e)
        series[e,m,q] = values
        if i == j == 1:
            assert stable == orbits-(e*m-e-m)
            assert top == (e-1)*(m-1)-8
            first.append(len(values))
        totals.append((int(min(i,j)==1),len(values),count,orbits,stable))
    assert tuple(map(sum,zip(*totals))) == (61,2116,1133,32919,21017)

    assert (len(first),sum(first)) == (19,613)
    assert series[5,6,8] == [1,0,1,1,2,2,3,2,4,2,3,1,1]
    radical = read("results/radical202.log").splitlines()
    assert radical[-1] == "cases reduced maximum 25 4 7"
    indices = [int(row.split()[-1]) for row in radical[1:-1]]
    assert (len(indices), indices.count(1), max(indices)) == (25,4,7)
    term = read("results/terminal202.log").splitlines()
    assert [x for x in term if not x.startswith("First ")] == [
        "Degree pairs 283 mixed parameters 14164 weights 5522",
        "Terminal defect in every pair: x + x^2",
        'Laurent matrices: e m output_weights',
        '4 9 10',
        '4 11 12',
        '4 13 14',
        '5 6 7',
        '5 7 8',
        '5 8 9',
        '5 9 10',
        '6 7 8',
        'Laurent pairs 8 weights 78 defect x + x^2']

    counts = []
    seen = set()
    for line in term:
        if not line.startswith("First "):
            continue
        words = line.split()
        e,m,q = map(int,words[1:4])
        key = (e,m,q)
        assert key not in seen
        seen.add(key)
        f = e*m-e-m
        S = f-q
        labels = [words.index(n) for n in ["B","E","Q","C"]] + [len(words)]
        B,E,Q,C = [list(map(int,words[i+1:j])) for i,j in zip(labels,labels[1:])]
        assert len(B) == len(E) == len(Q) == S+1
        assert B == B[::-1] and C == series[key]
        assert sum(Q) == sum(B)-sum(E)-comb(e+m,e)//(e+m)+sum(C)
        if S == e+m:
            assert Q == [int(k in (4,6)) for k in range(S+1)]
            assert sum(B) == e*m+2 and sum(E) == S
        counts.append((len(Q),len(C)))
    assert len(seen)==13 and tuple(map(sum,zip(*counts)))==(218,269)
    minor = read("results/minors202.log").splitlines()
    assert minor == [
        '4 rows [0, 1] columns [0, 4] sign -1',
        '5 rows [0, 1] columns [0, 5] sign -1',
        '6 rows [0, 1, 2, 3] columns [0, 2, 3, 6] sign -1',
        '7 rows [0, 1, 2, 3] columns [0, 4, 5, 7] sign -1',
        '8 rows [0, 1, 2, 3, 4, 5] columns [0, 2, 3, 4, 5, 8] sign -1',
        '9 rows [0, 1, 2, 3, 4, 5, 6] columns [0, 2, 3, 4, 5, 6, 9] sign 1',
        '10 rows [0, 1, 2, 3, 4, 5, 7, 9] columns [0, 2, 3, 4, 5, 6, 7, 10] sign -1',
        'Seven polynomial determinants agree by both methods.',
        'Signed grid checks by weight 4..10 45 66 325 435 1225 2080 3321 total 7497',
        'Cubic diagonal coefficient and equation (54) verified symbolically.']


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
        assert all("v3.202" in v and "PREPRINT" in v and
                   "1 January 2027" in v and v.split()[-2:] == ["/",str(i)]
                   for i,v in enumerate(texts,1))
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
    for path in args.builds:
        assert inspect(path, meta) == original, "Text, links, bookmarks or RGB differ: " + str(path)
        print(f"All {PAGES} pages agree in links, bookmarks, text and RGB at 100 and 200 dpi.")
        if args.strict:
            assert digest(path.read_bytes()) == RAW_HASH, (
                "Fresh build bytes differ from the reference build. See README.md for --strict.")
            print("Original build hash verified.")


if __name__ == "__main__":
    main()
