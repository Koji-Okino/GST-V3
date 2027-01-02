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
TITLE = 'Generative Structural Theory v3.211 — Length Ranks in Every Weight and Nonnegative Corrections at Mixed Gaps'
PAGES = 23
BOOKMARKS = [2, 4, 7, 12, 14, 19, 22]
EQUATIONS = 43
EQUATION_HASH = '7073d8d0bf1ff6936968896a78700fd5a195ee6959e84dca94dfe39881bbd4a1'
RAW_HASH = '25cc5f9c3b110a1872201e5de1df98d1b4f032ec44e844289a2b578e2dd1cccd'
PDF_HASH = '51df00c7ad080d26e7d4a5dc4b14d8a2ffa116139c5fa1a9a24075c8f15e8e6a'
SOURCES = {'paper.tex': '67d755c89f47e41b3cc0d8875c9884cfcd5e635394c3b9364cff6ea4448d736b', 'PROOF_ja.md': '051c3b17a63be5ffa4ba104f49132a33234fdef6982f35703999eb8d40f962b6', 'ZENODO.md': 'def2f3832b49611c2fc1e548128e12a3e053dbc3b3ad8d3a5023cccba8956c8e'}
LOGS = {'minors211': '78a03e150e2bc34c9267a334be5523c828e4d8791feaa9bba28b70de64b143fb', 'direct211': '894f63a6845d1c5a058fd9454ead14a109f5ca4321836536701bec72f96604c4', 'bounds211': 'e8f44b07aa4302ed5e97fc4c0fe0396063499f6a947a9bcbe2ddd9b92d3f87ac', 'grid211': '13d1950e6aba2c7a879fd86af34c277528edc38201d2f955940f2cb3b009197c', 'nodes211': 'ba86b718d6e616fc8f4c8e45854c07a8fa3a54cf1979344c8b53bb0c58026b36'}
# END RELEASE DATA

DOI = "10.5281/zenodo.25859608"
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
COMMAND = "python -B code/replay.py --full"
STUDIES = ('minors211', 'direct211', 'bounds211', 'grid211', 'nodes211')
EN = re.compile(r"\\begin\{equation\}(.*?)\\end\{equation\}", re.S)
JA = re.compile(r"\$\$(.*?)\\tag\{(\d+)\}\s*\$\$", re.S)
HEADER = f"""Version: v3.211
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
    assert "GST_v3.211_distribution.zip" in readme
    assert RAW_HASH in readme and PDF_HASH in readme
    assert keywords in tex
    for term in ("49999","5884","61539","95556","grid211.py","minors211.py","7912"):
        assert term in tex and term in ja
    for term in ("2s < M", "floor(pB/2)", "For M > 2p", "4 divides pB", "2M+4"):
        assert term in description
    for term in ("22 archive members", "covers 21 files", "reproduce seven transcripts"):
        assert term in readme
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert len(refs) == 3
    urls = {REPO, "https://orcid.org/" + ORCID, "https://doi.org/" + DOI}
    for i, ref in enumerate(refs, 1):
        assert ref.startswith(f"{i}. ")
        label, doi = ref.rsplit(" DOI ", 1)
        assert re.fullmatch(r"10\.5281/zenodo\.\d+", doi)
        assert doi in tex and doi in ja
        assert label.split(". ", 1)[1] in tex and ref in ja
        urls.add("https://doi.org/" + doi)
    assert len(urls) == 6
    for name, contents in zip(("paper.tex","PROOF_ja.md","ZENODO.md"), (tex,ja,meta)):
        assert digest(contents.encode()) == SOURCES[name], name + " digest mismatch"
    return keywords, refs, urls


def transcripts(read):
    for name in STUDIES:
        assert digest(read("results/"+name+".log").encode()) == LOGS[name], name


def coverage(tex,ja,read,pages=None):
    def lines(name):
        return read("results/"+name+"211.log").splitlines()
    en = [compact(z) for z in EN.findall(tex)]
    jp = [compact(z) for z,_ in JA.findall(ja)]
    def both(n,term):
        assert term in en[n-1] and term in jp[n-1],(n,term)
    bounds=lines("bounds")
    assert "triples 1700" in bounds and "weights_p_H_M_k 95556" in bounds
    thresholds = []
    for row in bounds[-6:]:
        p,H,prev,plain,cur,_,first,_,count = map(int,row.split())
        b = p*max(H,6)
        assert prev == min(b-2*p-3,(11*b+16)//17+2)
        assert plain == b//2 and cur == b//2-int(b%4==0)
        added=[M for M in range(cur,prev) if gcd(M,H)==1 and M>2*p
               and (M-p-1)*H-2*M>max(M,H)]
        assert first==added[0] and count==len(added)
        thresholds.append(list(map(str,(p,H,prev,cur,count))))
        both(7,"&".join(thresholds[-1]))
    grid=lines("grid")
    assert "Totals 248 426 248 6345" in grid
    assert "Triples grids cases_beyond_2M+4 35 108 73" in grid
    assert "Case p H M k P S 4 7 10 25 127 81" in grid
    assert "4 108 68 121 68 68" in grid
    both(42,"(127,81,108,68,121)")
    lo = grid.index("s cumulative_rank gain_over_previous")
    pos = grid.index("s N_s E_s N_s-E_s layer_rank")
    joint=[]
    for j in range(3):
        s,n,e,r,rho=map(int,grid[pos+6+j].split())
        a,v,d=map(int,grid[lo+1+j].split())
        assert s==a==j+5 and d>=rho
        joint.append(list(map(str,(s,n,e,r,rho,v,d-rho))))
        both(42,"&".join(joint[-1]))
    assert len(grid)-grid.index("Below p H M k b cutoff S r_b rho_b")==12
    assert grid[-2]=="Below totals: labels columns Euler exchange nonzero_exchange_terms"
    assert grid[-1]=="852 2113 67 9 357"
    both(43,r"R=\sum_{w(m)=M+2}\frac{(c)_{\ell(m)}}{m!}\,[m]")
    both(43,r"-\sum_{w(m)=M+1}\frac{(c)_{\ell(m)}}{m!}\,[m]")
    both(43,r"b[(b-1)\epsilon_2+\epsilon_3]-[b\epsilon_2]")
    for line in grid[-11:-2]:
        p,H,M,k,b,cut,S,r,rho = map(int,line.split())
        assert M<2*p and b==M//2+1 and k==2*M+3
        assert cut==S+1 and r==rho+1 and rho==M%2
    if pages is not None:
        for page,data in [(2,thresholds),(19,joint)]:
            numbers=[v for row in data for v in row]
            pdf = [z.strip() for z in pages[page].splitlines()]
            assert any(pdf[j:j+len(numbers)]==numbers for j in range(len(pdf)))
    assert lines("nodes")[3]=="Initial b-lines by n=0..8 4 18 31 46 63 82 103 126 151"
    assert sum(map(int,lines("nodes")[3].split()[-9:]))==624
    for part in (tex,ja):
        assert r"4+\sum_{n=1}^{8}(n^2+10n+7)=624" in compact(part)
    assert lines("nodes")[2]=="216 3456 660 624 4116"
    assert lines("nodes")[-1]=="Total 108 1944 61539 913 941 381 74272 20454 1812 422 1390"
    direct = lines("direct")
    assert direct[-1]=="Minors, rows, entries, subsets 36 135 945 7912"
    assert sum(int(line.split()[-1]) for line in direct[1:-1])==7912
    minors=lines("minors")
    assert minors[-1].endswith("checks 12") and len(minors)==13
    study=run_path(str(BASE/"code/minors211.py"))
    profiles=study["DATA"]
    assert len(profiles)==12
    both(32,"("+r"\varnothing"+","+",".join(study["COLS"][1:])+")")
    for key,(a,b) in study["BLOCKS"].items():
        both(32,key+":"+a+r"\leftrightarrow"+b)
    for j,(t,H,u,cols,words) in enumerate(profiles):
        assert list(map(int,minors[j].split()[:4]))==[t,H,u,len(cols)]
        for line in direct[1+3*j:4+3*j]:
            assert list(map(int,line.split()[:3]))==[t,H,u]
        prefix=r"\ge" if H>=7 or t<2 or (H==6 and t==2) else ""
        both(33,f"{t}&{u}&{prefix}{H}&{cols}&"+r",\ ".strip().join(words.split()))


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
        assert all("v3.211" in v and "PREPRINT" in v and
                   "2 January 2027" in v for v in texts)
        assert [a[2] for a in doc.get_toc()] == BOOKMARKS and BOOKMARKS
        printed_command("\n".join(texts))
        first = characters(texts[0])
        assert characters(keys) in first
        assert characters(TITLE.split(" \u2014 ")[1]) in first
        combined = characters("\n".join(texts))
        assert all(characters(r.rsplit(" ",1)[1]) in combined for r in refs)
        assert REPO in combined
        assert "624" in texts[21] and "The nullity" in texts[20]
        assert "A direct count" in texts[18] and "The centered quadratic" in texts[12]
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
    coverage(tex,ja,read)
    print("English and Japanese sources, three theorems, metadata and five study logs OK.")
    print("216 interpolation grids, 108 layers, 61539 entries and 36 direct determinant tests OK.")
    print("35 triples, 248 intersections, 426 layers and nine further negative terms OK.")
    print("1700 triples, 95556 row weights, 12 profiles and six threshold rows OK.")
    print("624 initial parallel lines and nine kernel bases in (43) OK.")
    path = BASE / PDF
    assert list(BASE.rglob("*.pdf")) == [path] and digest(path.read_bytes()) == PDF_HASH
    original = inspect(path, meta)
    coverage(tex,ja,read,original[2])
    print("Tables (7) and (42) agree in both sources, logs and PDF.")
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
