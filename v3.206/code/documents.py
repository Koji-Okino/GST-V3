"""Source, metadata and PDF comparisons. Supply fresh TeX builds as arguments."""
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
run_path(str(BASE / "code/limit.py"))

import argparse
from hashlib import sha256
from math import gcd
import re
import unicodedata

PAGES = 26
EQUATIONS = 46
LINKS = 8
TITLE = 'Generative Structural Theory v3.206 — Flatness for Arf Semigroups, Sharp Weight Bounds and Centered Fourth Powers'
RAW_HASH = 'e9c7fc8d5b650aaf9a4e537f4d9e89205d607d167d6b70b4a15bca6468a5c67d'
PDF_HASH = '7934e2b2d22f39b987503302fb54a5628087c9e718064ce3b9b7a3f355c836ea'
EQUATION_HASH = 'c60cdbc91fafd67f961371eb54a121ccd2d280ebbf4d408be3a16c41ece015db'

PDF = "GST_v3.206_EN.pdf"
DOI = "10.5281/zenodo.25828103"
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
MANIFEST = "SHA256SUMS.txt"
STUDIES = ('profile206', 'witness206', 'quotient206', 'top206', 'mixed206', 'quartic206', 'slots206', 'sharp206', 'cross206')
SCRIPTS = STUDIES + ("documents", "tamper206")
EN = re.compile(r"\\begin\{equation\}(.*?)\\end\{equation\}", re.S)
JA = re.compile(r"\$\$(.*?)\\tag\{(\d+)\}\s*\$\$", re.S)
HEADER = f"""Version: v3.206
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
    names.add("code/quartic206.json")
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
    assert all(("\u5b9a\u7406"+str(i)+"\n") in ja for i in range(1,4))
    assert tex.count(r"\sect{") == len(re.findall("^## [1-7]\uff0e",ja,re.M)) == 7
    assert r"L_\Gamma\le\dim_K\mathcalC_\Gamma\leU\le2^g" in compact(en[4])
    assert r"2g_\Gamma" in compact(en[45])
    for source in (tex,ja):
        assert r"N(-1)=6\eta(1+(-1)^H)" in compact(source)
    assert r"\eta(1-x)V" in compact(en[43])



def table_rows(block, records):
    """Check the data in (46), independent of the display digest."""
    values = {}
    for m,h,q,L,dim,g,*_ in records:
        # For residue r, a minimal representative needs fewer than m
        # copies of either non-m generator. The total number of gaps is
        # the sum of the missing initial classes in each progression.
        apery = [min(i*h+j*q for i in range(m) for j in range(m)
                     if (i*h+j*q)%m == r) for r in range(m)]
        genus = sum((v-r)//m for r,v in enumerate(apery))
        assert genus == g
        if (m,h)==(7,13):
            assert apery == [0,50,51,38,25,26,13]
        assert (m,h) not in values
        values[m,h] = (m,h,q,L,dim,2*genus)
    assert len(values)==26
    expected = [values[pair] for pair in [(6,13),(7,13),(6,19)]]
    data = compact(block).split(r"\hline")[1].split(r"\end{array}")[0]
    rows = [tuple(map(int, s.split("&"))) for s in data.split(r"\\")]
    assert rows == expected, ("Table (46) differs from computed values",rows,expected)
    return expected


def printed_rows(page, rows):
    body = page.split("2g\u0393\n",1)
    assert len(body)==2 and "(46)" in body[1]
    numbers=body[1].split("(46)",1)[0].split()
    assert numbers==[str(a) for row in rows for a in row], "PDF table (46) mismatch"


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
    assert "Flatness for this entire family remains open." in abstract
    assert "Final distribution" in readme and "GST_v3.206_distribution.zip" in readme
    assert digest(meta.encode()) == "0fd32a302d653281b765f5feda1e298e0752d9c675374659bd81847956acf2c3"
    assert "5ed9a5c31a456501ee38edf5de486c8d7fc4cf0e33ea1bda0f16e96598d2c533" in readme
    assert digest(tex.encode()) == "4710f2591f492d447b8a85cf95f363a433b18d02c2b6226ab2262981032c5994"
    assert digest(ja.encode()) == "52a4c1176944456f2180bbd6976d8a9992aea71cc22405d3d6e37216cc65c012"
    assert RAW_HASH in readme and PDF_HASH in readme
    assert keywords in tex
    snippet = tex.split(r"\subhead{Abstract}", 1)[1].split(r"\subhead{Keywords}", 1)[0]
    literal = snippet.replace("$", "").replace(r"\ge", ">=").replace(r"\le", "<=")
    literal = literal.replace(r"\{", "{").replace(r"\}", "}")
    assert characters(literal) == characters(abstract), "Abstract mismatch"
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert len(refs)==5 and refs[4].endswith("https://doi.org/10.48550/arXiv.1710.05391")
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
        'profile206': 'e6fade79092fbf9405f8f177574b38ded28fb3d5144144cdabb50d233d1df0f7',
        'witness206': 'b6e5dd95d89c904c19001d6c8e325b726ef9e110fc02688eef315c36591c08cb',
        'quotient206': '3d4fb57c098660c4ecc1b849d223705f18ae306ccf4b468e67b6d6d8b50c86c6',
        'top206': 'b51396d350b85f8b5b258e4c4373cafdeec537fe0c76b3dacfca88380f934817',
        'mixed206': 'e0740500ce280758b0801fc980ee3f8fea438f423125133c336bf4ce0d4ad9fc',
        'quartic206': 'b564815954bd66d1c6eef7c4c9d91dcc607e748046a07da6b3bf987b433f0e0c',
        'slots206': '49724ccfc07960d32bb389f2a4b15a5600e4da6fb09c90fb0b88b6b5b2727388',
        'sharp206': '73ffd775c825d8af91cfa934e11d304d1fe002e6b8c99ac474ee7c88426fc695',
    }
    expected["cross206"] = "e0edc879317137174d4c966c2fd210d615040aa4a2a274a2b3adfedc8935b621"
    assert tuple(expected)==STUDIES
    for key, h in expected.items():
        assert digest(read("results/"+key+".log").encode("utf8"))==h
    assert digest(read("code/quartic206.json").encode("utf8"))=="0c410f002d361d58b5021aca46491da1dfee412442a384fd8bd4f0d1260d1f16"


COMMAND = "python -B code/replay.py --full"


def printed_command(page):
    # Preserve code points: no whitespace folding or dash normalization.
    lines = [v.strip() for v in page.splitlines() if "replay.py" in v]
    assert lines == [COMMAND], ("Unexpected command on page 26", lines)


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
        assert all("v3.206" in v and "PREPRINT" in v and
                   "1 January 2027" in v and v.split()[-2:] == ["/",str(i)]
                   for i,v in enumerate(texts,1))
        assert [a[2] for a in doc.get_toc()]==[2,4,6,8,11,19,23]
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
    records = [list(map(int,r.split())) for r in read("results/mixed206.log").splitlines()[1:-1]]
    assert len(records)==26 and sum(2*r[5]+1 for r in records)==1046
    assert sum(len(r)-6 for r in records)==646 and sum(r[3] for r in records)==26760
    for m,w,q,length,dim,g,*a in records:
        assert gcd(m,w)==1 and q==(m-4)*w-2*m>max(m,w)
        assert sum(a)==dim==w*(w+1)+(3*(3*w-13)//2 if m==6 else 0)
        assert 2*g==(m-1)*(w-1)-{6:24,7:20}.get(m,16)
    rows = table_rows(EN.findall(tex)[45], records)
    assert rows == table_rows(JA.findall(ja)[45][0], records)
    print("Numbered equations, metadata and nine study transcripts OK.")
    path = BASE / PDF
    assert list(BASE.rglob("*.pdf")) == [path] and digest(path.read_bytes()) == PDF_HASH
    original = inspect(path, meta)
    printed_rows(original[2][24],rows)
    assert "N(-1)=6\u03b7(1+(-1)H)" in characters(original[2][22])
    print("Both sources and PDF match all 18 entries of (46). Apéry and parity OK.")
    print(f"{PAGES} pages, {EQUATIONS} equation numbers and {LINKS} external links OK.")
    print("Page 26 command verified with two ASCII hyphens.")
    for path in args.builds:
        assert inspect(path, meta) == original, "Text, links, bookmarks or RGB differ: " + str(path)
        print(f"All {PAGES} pages agree in links, bookmarks, text and RGB at 100 and 200 dpi.")
        if args.strict:
            assert digest(path.read_bytes()) == RAW_HASH, (
                "Fresh build bytes differ from the reference build. See README.md for --strict.")
            print("Original build hash verified.")


if __name__ == "__main__":
    main()
