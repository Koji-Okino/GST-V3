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
EQUATIONS = 46
LINKS = 9
TITLE = 'Generative Structural Theory v3.205 — Stable Sets, Polynomial Deformations and a Boundary Correction for First Differentiation'
RAW_HASH = '83f583803bb8d5c61efbc065064d13ba74591eef12149cf5ec23bf08a9621dba'
PDF_HASH = '351b784408acfcede9d132be1baf2b940196b5c7693734a5587ffd8982f8db3d'
EQUATION_HASH = '6dc1b71c5c63b7ed8660895d365c69cab24f1d4a4fd405f4dfccf3dbefeadf25'

PDF = "GST_v3.205_EN.pdf"
DOI = "10.5281/zenodo.25820738"
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
MANIFEST = "SHA256SUMS.txt"
STUDIES = ('stable205', 'apery205', 'pair205', 'laurent205', 'dense205', 'cross205', 'audit205', 'border205', 'socle205')
SCRIPTS = STUDIES + ("documents", "tamper205")
EN = re.compile(r"\\begin\{equation\}(.*?)\\end\{equation\}", re.S)
JA = re.compile(r"\$\$(.*?)\\tag\{(\d+)\}\s*\$\$", re.S)
HEADER = f"""Version: v3.205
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
    names.add("code/apery205.csv")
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
    assert tex.count(r"\begin{theorem}") == 3
    assert all(("\u5b9a\u7406"+str(i)+"\u3000") in ja for i in range(1,4))
    assert tex.count(r"\sect{") == len(re.findall("^## [1-7]\uff0e",ja,re.M)) == 7
    assert r"\dimQ_1&=2\gamma_p+R_p+\varepsilon_\Gamma" in compact(en[35])
    assert "6&13&3&14&182&39&221&466&36" in compact(en[40])
    assert "7&15&4&16&1360&589&1949&1881&48" in compact(en[43])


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
    assert "The arithmetic term is positive exactly when M<=2p." in abstract
    assert "Final distribution" in readme and "GST_v3.205_distribution.zip" in readme
    assert digest(meta.encode()) == "cfa8056f537c85e7875dafa31d7e58db78fa9b8cbbaa4c03998479930e8be168"
    assert '5ed9a5c31a456501ee38edf5de486c8d7fc4cf0e33ea1bda0f16e96598d2c533' in readme
    assert 'Of 222 Laurent weights, 171' in tex and '51 certify termination' in tex
    assert all(t in ja for t in ('222\u91cd\u307f', '171\u91cd\u307f', '51\u91cd\u307f'))
    assert RAW_HASH in readme and PDF_HASH in readme
    assert keywords in tex
    snippet = tex.split(r"\subhead{Abstract}", 1)[1].split(r"\subhead{Keywords}", 1)[0]
    literal = snippet.replace("$", "").replace(r"\ge", ">=").replace(r"\le", "<=")
    literal = literal.replace(r"\{", "{").replace(r"\}", "}")
    assert characters(literal) == characters(abstract), "Abstract mismatch"
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert len(refs)==6 and refs[5].endswith("https://doi.org/10.48550/arXiv.1710.05391")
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
        'stable205': 'ed979186f4666f794c46c6da842f0af36b0e498ef4caa894a21d43986b6ffca2',
        'apery205': 'e692e63b1eb13ce2a67cf477e906262ddb60982d936f2d0dc8c8971f98efb26d',
        'pair205': '653581f7935b06a5e4d6e5208fdfc8493951e8a3803e97f006151a4edc279e93',
        'laurent205': '636573f8d20960b584b9f84ff7ab60c24782900b986215cb0e25851fa4041ab6',
        'dense205': '3bdfa52bec2382a46a371f74433f8127369bc64f6a6a74255775a29367ae4a47',
        'cross205': '7b3fb936213f7aa54fe6c01c66955fba1347c0059ece0f5b54267042680850f0',
        'audit205': 'bb8731fc75baff9170f81ef30dac58817adb06ee76995ca10f6f045d3984227c',
        'border205': 'aa8f4d5eae30fe1b3922da0f483c988a4814221e138e93e4fa13da56a73618fb',
        'socle205': '26425baf7c62b44afbf229caa70a1a13787b72c9401233d2178f12a4eca1e750',
    }
    assert tuple(expected)==STUDIES
    for key, h in expected.items():
        assert digest(read("results/"+key+".log").encode("utf8"))==h
    assert digest(read("code/apery205.csv").encode("utf8"))=="7a2d87262bf467df36db7c1041855437031401cd8177aa85604ac02c88de7613"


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
        assert all("v3.205" in v and "PREPRINT" in v and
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
    weights = [r.split() for r in read('results/apery205.log').splitlines() if r[:1].isdigit()]
    assert len(weights)==10 and all(len(a)==int(a[4])+6 and int(a[-1]) for a in weights)
    assert sum(len(a)-5 for a in weights)==171
    assert sum(int(a[0].split(',')[0]) for a in weights)==51
    print("Laurent weights verified: 171 through the tops plus 51 terminal zeros.")
    print("Numbered equations, metadata and nine study transcripts OK.")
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
