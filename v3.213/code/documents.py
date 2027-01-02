"""Check numbered displays, registration data, study logs and PDF output."""
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import argparse
import re
import unicodedata

BASE = Path(__file__).resolve().parents[1]
replay = run_path(str(BASE / "code/replay.py"))
inventory, snapshot = replay["inventory"], replay["snapshot"]
PDF = replay["PDF"]

# BEGIN RELEASE DATA
DOI = '10.5281/zenodo.25860683'
TITLE = 'Generative Structural Theory v3.213 — Top Weights and Equal-Mass Intersections at Mixed Gaps'
STUDIES = ('cluster213', 'stable213', 'audit213', 'top213', 'strict213', 'sign213', 'cross213')
PAGES = 29
BOOKMARKS = [[1, 'The correction at a mixed gap', 2], [1, 'The local intersection at equal masses', 5], [1, 'The joint tests', 12], [1, 'The first surviving class', 15], [1, 'One more weight above the boundary', 18], [1, 'Coefficients at and below the boundary', 20], [1, 'Growing deficits at fixed height', 25], [1, 'Evidence and open questions', 28]]
EQUATIONS = 57
THEOREMS = 6
EQUATION_HASH = '326942173ec3c790b7ffd2ccdd02615c825521d11ea11c3d1c057e37c3e3f340'
RAW_HASH = 'e3399415efdba3a331fa8bbeb0a3c630bfa4cf2a09d449d21954577e9225a6b2'
PDF_HASH = '076e5a0c808a2f6dac9374b4171a446e925502d59b2f9773941b6315d889294b'
SOURCES = {'paper.tex': '609e429328d39f05b812362d33df3726a28842361a8cbe9d3a78ca217e082b36', 'PROOF_ja.md': '0c1130c13f890982545151697e06b3374d5bd4cd82ebbd2aacac9f2661ea7af9', 'ZENODO.md': '1d8762a98befcf11a12d24bb17142abaeb6e41959d621b7723591825ee38dad5'}
LOGS = {'cluster213': '28dd33e416dfb1dfa262fe3a9fd1bac93e896f43359f14b1e6a85d09267291eb', 'stable213': 'e70f5603c1ecad531fa359ca7175c75c571edad014472908e6eafb9245069c24', 'audit213': '4b3d7836501683a53df88876e85f7a944941a07eb052e73d7b51ae114b220793', 'top213': '8e162796fb049b15e45793cbcdfd10041cc306a8566eef60fab10cebe5f052ea', 'strict213': '4701b535cca5a4d6d693041e12ad0ad716639188c7c573933087488a33812870', 'sign213': 'b682f069147f02bde1ae50e6bcef6837f33ac7d8bf0a3345ae8d3a319dbbdd95', 'cross213': '399a0152c7a6c7c51a3578648ef96b6c39cf295ad02f3f3b28dfc4afa3718f25'}
EN = re.compile('\\\\begin\\{equation\\}(.*?)\\\\end\\{equation\\}', re.S)
JA = re.compile('\\$\\$((?:(?!\\$\\$).)*?)\\\\tag\\{(\\d+)\\}\\s*\\$\\$', re.S)
# END RELEASE DATA
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
COMMAND = "python -B code/replay.py --full"
HEADER = f"""Version: v3.213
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


def characters(s):
    return compact(unicodedata.normalize("NFKC", s).replace("\u2212", "-"))


def equations(tex, ja):
    en, jp = EN.findall(tex), JA.findall(ja)
    assert len(en) == len(jp) == EQUATIONS > 0
    assert [k for _, k in jp] == [str(i) for i in range(1, EQUATIONS+1)]
    assert all(compact(v) for v in en)
    assert all(compact(a) == compact(b) for a, (b, _) in zip(en, jp)), "Display mismatch"
    data = "\n".join(map(compact, en)).encode("utf8")
    assert digest(data) == EQUATION_HASH, "Changed numbered equations"
    assert tex.count(r"\begin{theorem}") == tex.count(r"\end{theorem}") == THEOREMS


def metadata(tex, ja, readme, meta):
    assert re.findall(r"^## (.*)$", meta, re.M) == [
        "Title", "Description", "Keywords", "References"]
    parts = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
    assert len(parts) == 5
    header, title, description, keys, bibliography = parts
    assert header == HEADER and title == TITLE and "v3.213" in title
    assert description.endswith("\n\n"+REPOSITORY)
    abstract = description[:-(len(REPOSITORY)+2)]
    assert abstract.strip() and REPO not in abstract
    assert "," in keys and compact(keys) in compact(tex)
    assert compact(title) in compact(tex) and compact(title) in compact(readme)
    assert all(DOI in s for s in (tex, ja, readme))
    assert COMMAND in tex and COMMAND in readme and COMMAND in ja
    assert "PREPRINT" in tex and "DRAFT" not in tex.upper()
    assert "Final distribution" in readme
    assert PDF in readme and "GST_v3.213_distribution.zip" in readme
    assert "nine transcripts" in readme and "nine transcripts" in tex
    assert "top213.py" in tex and "top213.py" in ja and "top213.py" in readme
    if "Original typeset PDF SHA-256" in readme:
        assert RAW_HASH in readme
    if "Distributed PDF SHA-256" in readme:
        assert PDF_HASH in readme
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert refs
    urls = {REPO, "https://orcid.org/"+ORCID, "https://doi.org/"+DOI}
    for i, ref in enumerate(refs, 1):
        assert ref.startswith(f"{i}. ") and " DOI " in ref
        label, doi = ref.rsplit(" DOI ", 1)
        assert re.fullmatch(r"10\.5281/zenodo\.\d+", doi)
        assert doi in tex and doi in ja
        assert compact(label.split(". ", 1)[1]) in compact(tex), ref
        assert compact(ref) in compact(ja), ref
        urls.add("https://doi.org/"+doi)
    assert len(urls) == len(refs)+3
    for name, s in (("paper.tex", tex), ("PROOF_ja.md", ja), ("ZENODO.md", meta)):
        assert digest(s.encode()) == SOURCES[name], name + " digest mismatch"
    return keys, refs, urls


def transcripts(read):
    assert len(STUDIES) == 7 and set(STUDIES) | {"documents","tamper213"} == set(replay["SCRIPTS"])
    for name in STUDIES:
        data = read("results/"+name+".log")
        assert data.strip() and digest(data.encode()) == LOGS[name], name


def worked_examples(tex, ja, read):
    """Compare the prose and the unnumbered table with the program output."""
    stable = read("results/stable213.log").splitlines()
    sign = read("results/sign213.log").splitlines()

    def vector(lines, prefix):
        row, = [s[len(prefix):] for s in lines if s.startswith(prefix)]
        return [int(x) for x in row.split()]

    v3 = vector(sign, "Deficit3 p H first_offset coefficient vector 6 19 11 11 ")
    v5 = vector(stable, "d H p_min j a vector 5 8 17 11 3 ")
    assert len(v3) == 16 and len(v5) == 20
    rows = [vector(stable, f"Example (57) {u} ") for u in range(5, 9)]
    assert all(a-b-c == total for a,b,c,total in rows)
    assert [r[-1] for r in rows] == v5[-4:]
    assert max(v5[:-1]) < 0 < v5[-1] == 3
    for source in (tex, ja):
        for vec in (v3, v5):
            assert source.count("$" + ",".join(map(str, vec[-4:])) + "$") == 1
        assert source.count("$3x^{4p+11}$") == 1
        table = source.split(r"L_8(5,u)\\\hline")
        assert len(table) == 2
        values = compact(table[1].split(r"\end{array}", 1)[0]).rstrip("\\")
        assert values.split(r"\\") == ["&".join(map(str, [u]+row))
                                         for u, row in enumerate(rows, 5)]


def printed_command(text):
    lines = [s.strip() for s in text.splitlines() if "replay.py" in s]
    assert lines == [COMMAND], ("Unexpected printed command", lines)


def inspect(path, meta):
    import pymupdf
    keys, refs, urls = meta
    with pymupdf.open(path) as doc:
        assert len(doc) == PAGES > 0
        assert doc.get_toc() == BOOKMARKS
        assert doc.metadata["title"] == TITLE and doc.metadata["keywords"] == keys
        assert doc.metadata["author"] == "Koji Okino"
        assert doc.metadata["subject"] == "DOI "+DOI
        links = [(p.number, x["uri"], tuple(x["from"]))
                 for p in doc for x in p.get_links() if "uri" in x]
        assert {x[1] for x in links} == urls, links
        texts = [p.get_text() for p in doc]
        assert all(v.strip() and "\ufffd" not in v for v in texts)
        printed_command("\n".join(texts))
        first = characters(texts[0])
        assert characters(TITLE.split(" — ")[-1]) in first
        assert "v3.213" in first and DOI in first and characters(keys) in first
        combined = characters("\n".join(texts))
        assert all("PREPRINT" in page and "DRAFT" not in page for page in texts)
        assert "-13,-6,-2,11" in characters(texts[23])
        assert "-57,-39,-30,3" in characters(texts[26])
        assert "3x4p+11" in characters(texts[26])
        assert "nondecreasingorder" in characters(texts[15])
        assert REPO in combined
        assert all(r.rsplit(" ", 1)[1] in combined for r in refs)
        # Equation numbers are right-aligned on the text area, not the page.
        numbers = []
        for page in doc:
            words = page.get_text("words")
            for i, z in enumerate(words):
                if (z[0] > 0.80*page.rect.width and
                        (z[7] == 0 or z[0]-words[i-1][2] > 5) and
                        re.fullmatch(r"\(\d+\)", z[4])):
                    numbers.append(int(z[4][1:-1]))
        assert numbers == list(range(1, EQUATIONS+1)), numbers
        images = [[digest(p.get_pixmap(dpi=d).samples) for d in (100, 200)] for p in doc]
        return links, doc.get_toc(), texts, images


def main():
    parser = argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--strict", action="store_true", help="Also require matching build bytes.")
    parser.add_argument("builds", type=Path, nargs="*")
    args = parser.parse_args()
    if args.strict and not args.builds:
        parser.error("--strict requires a fresh build")

    def read(name):
        return (BASE/name).read_bytes().decode("utf8")

    tex, ja = read("paper.tex"), read("PROOF_ja.md")
    equations(tex, ja)
    meta = metadata(tex, ja, read("README.md"), read("ZENODO.md"))
    transcripts(read)
    worked_examples(tex, ja, read)
    print("Both worked examples and the four rows following (57) agree with the logs.")
    print(f"English and Japanese sources agree on {EQUATIONS} numbered equations.")
    print(f"{THEOREMS} theorem environments, {len(meta[1])} references and seven study logs checked.")
    path = BASE/PDF
    assert list(BASE.rglob("*.pdf")) == [path] and digest(path.read_bytes()) == PDF_HASH
    original = inspect(path, meta)
    print(f"{PAGES} pages, {len(BOOKMARKS)} bookmarks, {len(original[0])} external links checked.")
    print("Replay command verified with two ASCII hyphens.")
    for path in args.builds:
        assert inspect(path, meta) == original, "Text, links, bookmarks or RGB differ: " + str(path)
        print(f"All {PAGES} pages agree in links, bookmarks, text and RGB at 100 and 200 dpi.")
        if args.strict:
            assert digest(path.read_bytes()) == RAW_HASH, "Reference build hash mismatch"
            print("Original build hash verified.")


if __name__ == "__main__":
    main()
