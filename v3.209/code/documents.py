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
TITLE = 'Generative Structural Theory v3.209 — An Explicit Bound for First Differentiation at Mixed Gaps'
PAGES = 29
BOOKMARKS = [2, 6, 9, 13, 17, 23, 25, 28]
EQUATIONS = 52
EQUATION_HASH = '6ccc63fcf0ea373349ceb4296980789f89ab9740af9a2fd79318e7a8b1aeb664'
RAW_HASH = 'b29237f5f97cde288ef5fc0186afb37d25429f25ee089622a56652e54c6bf555'
PDF_HASH = 'aa0f6506556ccbce4e9dbc7fe662638dd56de69c121672def03ecbc6847e6892'
SOURCES = {'paper.tex': '4cd3a589a79f619dfaae09862a786aa176115fdf5946b42573b48d121cd101f4', 'PROOF_ja.md': 'd8906382ad3322250cd4fb6381dac865d6ce1d04db57738688fb424f061119ad', 'ZENODO.md': '86afe112a1fe2543440d78dec187a74f4875e90a779047748ccd0a819ff4f4b2'}
LOGS = {'gram209': 'a4b31c5bf5e81eb0360af68d2876ee15e08c7cc7485fad2e8fdc632166434c90', 'grid209': '9929c1ba0a43073b7b3c3203a133ed60ca36cdf21df379143c9044104f234c1d', 'ranks209': '3e5f1c9172c246ed3057692c574d708bc54b77f74128a6a077ccf9c0970acafa', 'boundary209': 'dc2060a2cae4bcd452a206094292279c00bec03e792f269911df7d9bd711728d', 'crossrank209': '06bf136b80e3c0e43235fffc738a11d31280c53490299af982af4643af7ac08e', 'crossgrid209': '7bc6fd1e5920624ba58056cadc73e754ed910e45325508cc6c3e396740996432'}
# END RELEASE DATA

DOI = "10.5281/zenodo.25836858"
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
COMMAND = "python -B code/replay.py --full"
STUDIES = ('gram209', 'grid209', 'ranks209', 'boundary209', 'crossrank209', 'crossgrid209')
EN = re.compile(r"\\begin\{equation\}(.*?)\\end\{equation\}", re.S)
JA = re.compile(r"\$\$(.*?)\\tag\{(\d+)\}\s*\$\$", re.S)
HEADER = f"""Version: v3.209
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
    assert tex.count(r"\begin{theorem}") == tex.count(r"\end{theorem}") == 5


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
    assert "GST_v3.209_distribution.zip" in readme
    assert RAW_HASH in readme and PDF_HASH in readme
    assert keywords in tex
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert len(refs) == 6
    urls = {REPO, "https://orcid.org/" + ORCID, "https://doi.org/" + DOI}
    for i, ref in enumerate(refs, 1):
        assert ref.startswith(f"{i}. ")
        if i <= 5:
            label, doi = ref.rsplit(" DOI ", 1)
            assert re.fullmatch(r"10\.5281/zenodo\.\d+", doi)
            assert doi in tex and doi in ja
            urls.add("https://doi.org/" + doi)
        else:
            label, url = ref.rsplit(" ", 1)
            assert url.startswith("https://doi.org/") and url in tex and url in ja
            urls.add(url)
    assert len(urls) == 9
    for name, contents in zip(("paper.tex","PROOF_ja.md","ZENODO.md"), (tex,ja,meta)):
        assert digest(contents.encode()) == SOURCES[name], name + " digest mismatch"
    return keywords, refs, urls


def transcripts(read):
    for name in STUDIES:
        assert digest(read("results/"+name+".log").encode()) == LOGS[name], name


def coverage(read):
    def lines(n):
        return read("results/"+n+"209.log").splitlines()[1:]

    # Generate both weights for every admissible M below the explicit threshold.
    pairs = [(p,h) for h,lo,hi in [(5,6,10),(6,5,7),(7,4,5),(8,4,5),
                                     (9,3,4),(10,3,4),(11,3,3),(12,3,3),
                                     (13,3,3),(14,3,3)] for p in range(lo,hi+1)]
    expected = []
    for p,h in pairs:
        beta = comb(h+p-2,p)
        for M in range(2*p+1, p*(max(6,h)-2)+1):
            if gcd(M,h) == 1 and (M-p-1)*h-2*M > max(M,h):
                for i in (2,3):
                    expected.append([p,h,M,p*max(h,6)+i,comb(h+p-1,p),beta,beta])
    rows = [list(map(int,r.split())) for r in lines("ranks")]
    assert len(pairs) == 20 and len(rows) == 394 and sorted(rows) == sorted(expected)

    records = lines("boundary")
    cases = [(3,13),(3,17),(4,9),(4,11),(4,13),(5,9),(8,7),(9,7)]
    assert len(records) == 33
    total = 0
    for i, (p,h) in enumerate(cases):
        summary, *data = records[4*i:4*i+4]
        a,b,M,q,length,delta,dim,top = map(int,summary.split()[-8:])
        assert (p,h,2*p,(p-1)*h-4*p) == (a,b,M,q)
        assert gcd(M,h) == 1 and q > max(M,h)
        assert delta == p*(p*(h-4)-1)//2
        gamma = comb(h+p-2,p-1)
        assert length == comb(M+h,M)//(M+h)-M*comb(h+p-2,p)+h*gamma+delta
        C,Q,E = [list(map(int,z.split()[1:])) for z in data]
        assert sum(C) == length and sum(Q) == dim == 2*gamma+delta
        assert len(Q) == top+1 and sum(E) == delta and len(E) == h+6*p-2
        assert E[-1] == 2 and E[4*p+4] == 1 and not any(E[:4*p+4])
        assert min(C+Q+E) >= 0
        total += length
    assert total == 17101 and records[-1].split()[-2:] == ["8","17101"]

    n = diag = zeros = values = 0
    for i, row in enumerate(lines("gram")):
        h, k, d, z, nums, vals = row.split()
        h, k, d, z = map(int, (h,k,d,z))
        assert (h,k) == (3+i//13, i%13) and z == d*(d-1)//2
        assert list(map(int,nums.split(","))) == [m for m in range(2,13) if gcd(m,h)==1]
        v = list(map(int,vals.split(",")))
        assert len(v) == len(nums.split(",")) and all(0<=x<=d for x in v)
        n += 1
        diag += d
        zeros += z
        values += len(v)
    assert (n,diag,zeros,values) == (39,454,4851,273)

    profiles = []
    count = 0
    a = b = 0
    grid = lines("grid")
    assert grid[-1].split() == "Differences 33 129 1680 515 286 33".split()
    assert sum(int(a[2])>=int(a[0])*(max(6,int(a[1]))-2)-1 for a in rows) == 50
    for row in grid[:-1]:
        if row.startswith("Totals "):
            p,h,m,k,x,y = map(int,row.split()[1:])
            assert (x,y) == (a,b)
            profiles.append((p,h,m,k,x,y))
            a = b = 0
            continue
        p,h,m,k,d,r,s,z,i,cut,x,y = map(int,row.split())
        assert 0 <= z <= i <= min(r,s) <= max(r,s) <= d
        assert i-cut == x and i-z == y and z <= cut
        if k <= m+2*p+2:
            assert s == z == cut
        if h>=5 and k<=m+2*p+4: assert i==z==cut
        a += x
        b += y
        count += 1
    assert count == 184 and len(profiles) == 8
    assert sorted(r[-2:] for r in profiles) == [(0,0)]*6+[(7,7),(8,8)]


def example(tex, ja, read, page=None):
    # Compare numbers directly, independently of the release file hashes.
    def get_row(name):
        rows = [tuple(map(int, line.split())) for line in
                read("results/"+name+".log").splitlines()
                if line.startswith("4 9 8 21 ")]
        assert len(rows) == 1
        return rows[0]
    row = get_row("grid209")
    alt = get_row("crossgrid209")
    assert row == (4,9,8,21,110,109,65,63,64,63,1,1)
    assert alt[:8]+alt[9:-1] == row and alt[8] == 110 and alt[-1] == 45
    y, s, z, i = row[5:9]
    assert y+s-alt[8] == i and i-row[9] == 1
    dims = f"{y},{s},{z},{i}"
    calc = f"{y}+{s}-{alt[8]}={i}"
    for source in (tex, ja) if page is None else (tex, ja, page):
        text = characters(source)
        for token in ("(4,9,8,21)", dims, calc):
            assert text.count(token)==1, ("Example mismatch", token)


def crosschecks(read):
    def rows(n):
        return read("results/"+n+"209.log").splitlines()[1:]
    tests = rows("crossrank")
    assert tests[-1] == "Agreement with ranks209 at 394 ranks across 197 triples and 6484 grades."
    flat = []
    grades = 0
    for line in tests[:-1]:
        p,h,m,top,d,b,r0,r1 = map(int,line.split())
        assert top == p*(h-1) and d == comb(p+h-1,p)
        grades += top+1
        for offset, rank in enumerate((r0,r1)):
            flat.append([p,h,m,p*max(h,6)+2+offset,d,b,rank])
    assert grades==6484 and len(flat)==394
    assert sorted(flat)==sorted(list(map(int,r.split())) for r in rows("ranks"))
    expected = {(p,h,m,k) for p,h,m,kmax in
                [(4,9,8,21),(4,15,7,22),(5,10,9,24),(6,9,11,26)]
                for k in range(kmax+1) if k!=1}
    records = rows("crossgrid")
    both = {tuple(map(int, r.split())) for r in rows("grid") if r.startswith("4 9 8 ")}
    headers = []
    for line in records:
        if line.startswith("Reflected "):
            headers.append(list(map(int,line.split()[3:])))
            continue
        t = tuple(map(int,line.split()))
        p,h,m,k,d,y,s,z,u,i,b,x,o,g = t
        assert t[:4] in expected
        expected.remove(t[:4])
        assert i==y+s-u and i-b==x and i-z==o and y-i==g
        assert 0<=z<=min(b,i) and i<=min(y,s) and max(y,s)<=u<=d
        if m==2*p:
            assert t[:8]+t[9:-1] in both
    assert not expected and len(records)==96
    assert headers==[[4,15,7,16,48,62,84],[5,10,9,12,36,48,72],[6,9,11,14,40,54,80]]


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
        assert all("v3.209" in v and "PREPRINT" in v and "DRAFT" not in v and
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
    crosschecks(read)
    example(tex, ja, read)
    print("Two sources, registration metadata, five theorems and six study logs OK.")
    print("1842 finite difference cases and 25 overlapping triples OK.")
    print("394 ranks, eight boundary cases, 39 Gram matrices and 184 grid weights OK.")
    path = BASE / PDF
    assert list(BASE.rglob("*.pdf")) == [path] and digest(path.read_bytes()) == PDF_HASH
    original = inspect(path, meta)
    example(tex, ja, read, original[2][15])
    print("Page 16 dimensions 109 65 63 64 and sum 110 agree across both sources, PDF and both logs.")
    print("394 second-prime ranks and 93 rational weights including 72 below M = 2p OK.")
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
