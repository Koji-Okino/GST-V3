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

PAGES = 22
EQUATIONS = 54
LINKS = 6
TITLE = 'Generative Structural Theory v3.204 — First Differentiation and Simultaneous Polynomial Powers at Mixed Gaps of Index Sum Three'
RAW_HASH = '20b4a1a4315827b39b60642566103f593fde306001886992b69efea0529bd96b'
PDF_HASH = '3ef6fe12866ac0e6ee84d4de0c837ec06f7b7df585ad8cd98371fb7b61c257d4'
EQUATION_HASH = '87013725db65997d57979a7acc4f819dda55e8f0f9eced81c4b210e876a24019'

PDF = "GST_v3.204_EN.pdf"
DOI = "10.5281/zenodo.25820721"
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
MANIFEST = "SHA256SUMS.txt"
STUDIES = ('top204', 'early204', 'transverse204', 'tail204', 'cross_tail', 'kill204', 'directkill', 'nodes204', 'laurent204', 'stable204', 'cert_inner', 'cert_tail', 'cross_kill')
SCRIPTS = STUDIES + ("documents", "tamper204")
EN = re.compile(r"\\begin\{equation\}(.*?)\\end\{equation\}", re.S)
JA = re.compile(r"\$\$(.*?)\\tag\{(\d+)\}\s*\$\$", re.S)
HEADER = f"""Version: v3.204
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
    names.update("code/" + x + ".py" for x in SCRIPTS + ("replay", "limit", "cross_strip", "cross_early"))
    names.update("results/" + x + ".log" for x in SCRIPTS)
    assert len(files) == 40 and set(files) == names, sorted(set(files) ^ names)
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
    assert tex.count(r"\begin{theorem}") == 2
    assert all(("\u5b9a\u7406"+str(i)+"\u3000") in ja for i in range(1,3))
    assert tex.count(r"\sect{") == len(re.findall("^## [1-8]\uff0e",ja,re.M)) == 8
    assert r"(x^6+x^8)[H-1]_x+x^{10}+x^{12}" in compact(en[2])
    assert r"\dim\mathcalC_{2g_\Gamma}=1" in compact(en[4])
    assert r"(4,168),(4,160)" in compact(en[51])
    assert "13&4&14&130&8&78&24" in compact(en[53])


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
    assert "Its dimension is 2H." in abstract
    assert "Final distribution" in readme and "GST_v3.204_distribution.zip" in readme
    assert digest(meta.encode()) == "b8a292aa6d03af3125bbbf1eb7148139d4ed135149786d30bf15beda3a58320c"
    assert RAW_HASH in readme and PDF_HASH in readme
    assert keywords in tex
    snippet = tex.split(r"\subhead{Abstract}", 1)[1].split(r"\subhead{Keywords}", 1)[0]
    literal = snippet.replace("$", "").replace(r"\ge", ">=").replace(r"\le", "<=")
    literal = literal.replace(r"\{", "{").replace(r"\}", "}")
    assert characters(literal) == characters(abstract), "Abstract mismatch"
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert len(refs)==3 and refs[2].endswith("DOI 10.5281/zenodo.25757894")
    assert refs[0].endswith("DOI 10.5281/zenodo.25820714")
    assert refs[1].endswith("DOI 10.5281/zenodo.25816289")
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
        'top204': (38, 'Strips, weights and minors 17 241 224'),
        'early204': (42, 'All 15 minors and six eliminations verified'),
        'transverse204': (6, 'Weight 10 transverse degree 5 zero and degree 7 determinant verified'),
        'tail204': (13, '11 signed determinant identities verified over Z[a,h].'),
        'cross_tail': (12, '7 8 OK'),
        'kill204': (16, 'Two joint ranks, three null vectors and four transverse tests verified.'),
        'directkill': (8, '5 11 jets 68 joint 42'),
        'nodes204': (62, 'F<=80, extra cases, F>50, output weights 56 4 41 1858'),
        'laurent204': (7, 'pairs, Q weights, C weights 5 102 161'),
        'stable204': (63, 'Pairs, coefficients, stable classes 225 26441 46997826'),
        'cert_inner': (2, 'Full-interval transverse determinant identities 6/6 over Z[c,d]'),
        'cert_tail': (12, 'All eleven signed products verified by inverse translation and Berkowitz recursion.'),
        'cross_kill': (10, 'Two joint minors, three kernels and four transverse identities verified.'),
    }
    assert tuple(expected)==STUDIES
    for name,(size,summary) in expected.items():
        rows = read("results/"+name+".log").splitlines()
        assert len(rows)==size and rows[-1]==summary
    assert "34 488" in read("results/top204.log")
    strips = [s.split() for s in read("results/top204.log").splitlines()
              if s.startswith("Binomial rows and Bareiss")]
    assert len(strips)==17 and sum(int(z[-1]) for z in strips)==16800
    assert sum(int(z[-5]) for z in strips)==224
    assert max(int(z[-3]) for z in strips)==1024
    early = read("results/early204.log")
    assert all(f"bidegree (105, 211) terms {n}" in early for n in (8697,8639))
    assert early.count("no projective root mod") == 6
    assert read("results/directkill.log").count("jets 68 joint 42")==5
    assert "68 joint 42" in read("results/directkill.log")
    assert "1 1 2 2 3 2 2 1" in read("results/laurent204.log")
    assert "Cyclic adjacent-sum counts match the gap recursion 225" in read("results/stable204.log")
    assert "F<=180 223" in read("results/stable204.log")


COMMAND = "python -B code/replay.py --full"


def printed_command(page):
    # Preserve code points: no whitespace folding or dash normalization.
    lines = [v.strip() for v in page.splitlines() if "replay.py" in v]
    assert lines == [COMMAND], ("Unexpected command on page 22", lines)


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
        assert all("v3.204" in v and "PREPRINT" in v and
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
    print("Numbered equations, metadata and thirteen study transcripts OK.")
    path = BASE / PDF
    assert list(BASE.rglob("*.pdf")) == [path] and digest(path.read_bytes()) == PDF_HASH
    original = inspect(path, meta)
    print(f"{PAGES} pages, {EQUATIONS} equation numbers and {LINKS} external links OK.")
    print("Page 22 command verified with two ASCII hyphens.")
    for path in args.builds:
        assert inspect(path, meta) == original, "Text, links, bookmarks or RGB differ: " + str(path)
        print(f"All {PAGES} pages agree in links, bookmarks, text and RGB at 100 and 200 dpi.")
        if args.strict:
            assert digest(path.read_bytes()) == RAW_HASH, (
                "Fresh build bytes differ from the reference build. See README.md for --strict.")
            print("Original build hash verified.")


if __name__ == "__main__":
    main()
