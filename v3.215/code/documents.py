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
DOI = '10.5281/zenodo.25865550'
TITLE = 'Generative Structural Theory v3.215 — Generic Rank Series at Mixed Gaps for All Indices p >= 3'
STUDIES = ('rank215', 'mass215', 'graph215', 'seed215', 'grid215', 'jets215', 'tri215', 'bound215', 'action215')
PAGES = 27
BOOKMARKS = [[1, 'The rank series and the result', 2], [1, 'One marked part and two marked parts', 5], [1, 'Cancellation of the triangle terms', 8], [1, 'The contribution at the boundary', 11], [1, 'Position changes in the truncated ring', 14], [1, 'Generation for every index', 17], [1, 'Specialization and scope', 22], [1, 'Exact images on blocks', 25], [1, 'Certificates and reproduction', 27]]
EQUATIONS = 68
THEOREMS = 6
EQUATION_HASH = '21c6498f7866c8b15f4ad6378d3a005572f737eb1bae90f8e7e27c312c3e6050'
RAW_HASH = '47a57786ffb57e2321cb8e9c29e37463dbf838335c62417c9f2f33eca08f864e'
PDF_HASH = '12f845d6848f7d35edb481c3128fbd1caedbeb42fdb490e1789ede064ad02ce0'
SOURCES = {'paper.tex': 'fd732ca66fd75aecb11152a90593f6dbf9d19143197edad6a664e87a43b3ce62', 'PROOF_ja.md': '7694e3287925074bd7e9fc9ee35d3d5f961372840633555607d813e5edd7605a', 'ZENODO.md': '84bab105267077c1066feb2430f918e5aec0c04869a46704049122f8c761b775'}
LOGS = {'rank215': 'd437feccbfa9debbaefb618265550e90a9dd9bdfa7bdae05f525bf3f813c2eb7', 'mass215': '19c631538af8748dae6cffe947adb46711e802155dc78615693220020fbb35fb', 'graph215': '36b6992b78325f0e515cc49f16a2942257f49afd9ee1c845e58ef8537d88124a', 'seed215': '921e47aa6bda02a02f5aef33ae6c324453c8f142134ff9bf66610788e3af3a07', 'grid215': 'bd245e620274ffc2ef9e9e6caf337665ea77660e7b293f0746f36254f181fab4', 'jets215': 'b75dd12e1aa11b2222b9d873974d183de63b15aa20cdc6375ad2e3435a0bf423', 'tri215': 'c825dabd3b4d8e3520adb736c3c590bd3cdebfff84f6c8e9e75e204adf012476', 'bound215': '37453344b96dc9b60570ec4c86ee47611c5cc4bfe09b5f4deeec8e27e9602a5a', 'action215': 'e0cf62b6ce840a6a0c6c11b60de3b820b765cdbd5522e5b5c467e87c9b6c256f'}
EN = re.compile('\\\\begin\\{equation\\}(.*?)\\\\end\\{equation\\}', re.S)
JA = re.compile('\\$\\$((?:(?!\\$\\$).)*?)\\\\tag\\{(\\d+)\\}\\s*\\$\\$', re.S)
# END RELEASE DATA
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
COMMAND = "python -B code/replay.py --full"
HEADER = f"""Version: v3.215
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
    assert tex.count(r"\begin{lemma}") == tex.count(r"\end{lemma}") == 1
    assert tex.count(r"\begin{theorem}") == tex.count(r"\end{theorem}") == THEOREMS


def metadata(tex, ja, readme, meta):
    assert re.findall(r"^## (.*)$", meta, re.M) == [
        "Title", "Description", "Keywords", "References"]
    parts = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
    assert len(parts) == 5
    header, title, description, keys, bibliography = parts
    assert header == HEADER and title == TITLE and "v3.215" in title
    assert description.endswith("\n\n"+REPOSITORY)
    abstract = description[:-(len(REPOSITORY)+2)]
    assert abstract.strip() and REPO not in abstract
    assert "," in keys and compact(keys) in compact(tex)
    assert compact(title) in compact(tex) and compact(title) in compact(readme)
    assert all(DOI in s for s in (tex, ja, readme))
    assert COMMAND in tex and COMMAND in readme and COMMAND in ja
    assert "PREPRINT" in tex and "Final distribution | Preprint" in readme
    assert "RESEARCH DRAFT" not in tex and "Research draft 01" not in readme
    assert "action215.py" in tex and "action215.py" in ja and "action215.py" in readme
    assert PDF in readme and "GST_v3.215_distribution.zip" in readme
    assert "eleven transcripts" in readme and "eleven transcripts" in tex
    assert "seed215.py" in tex and "seed215.py" in ja and "seed215.py" in readme
    assert "Original typeset PDF SHA-256\n"+RAW_HASH in readme
    assert "Distributed PDF SHA-256\n"+PDF_HASH in readme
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
    assert len(STUDIES) == 9 and set(STUDIES) | {"documents","tamper215"} == set(replay["SCRIPTS"])
    for name in STUDIES:
        data = read("results/"+name+".log")
        assert data.strip() and digest(data.encode()) == LOGS[name], name


def cross_read(read):
    def log(name):
        return read("results/"+name+".log")

    # Independently enumerate the allowed pairs of (36).
    rows = [line for line in log("rank215").splitlines() if line.startswith("p ")]
    assert len(rows) == 20
    spaces = pivots = 0
    for p, line in enumerate(rows, 3):
        assert line.startswith(f"p {p} ranks ")
        ranks = list(map(int, line.split()[3:]))
        J = [0, *range(2, p+1)]
        assert len(ranks) == 2*p+1
        for j, rank in enumerate(ranks):
            assert rank == sum(a+b <= j+1 and (a < b or (a == b and j % 2 == 0))
                               for a in J for b in J)
        assert ranks[-3:] == [p*(p+1)//2-1, p*(p-1)//2, p*(p+1)//2]
        spaces += len(ranks)
        pivots += sum(ranks)
    assert spaces == 520 and pivots == 34145
    assert "Parameter pairs 64 partition cases 17000" in log("graph215")
    vals = [s.split() for s in log("mass215").splitlines() if s.startswith("Short kernel M ")]
    assert len(vals) == 5 and sum(1+int(t[-3]) for t in vals) == 129
    assert "4830 each" in log("jets215")
    assert "19 identities, n=0..18" in log("mass215")
    # Twelve columns at four offsets. Each parity occurs twice.
    layers = sum(p+1 for p in range(3, 13))
    per = layers * 12 * 2
    action = log("action215")
    assert f"{6*per} ring checks, {per} per operator and parity" in action
    assert f"{5*per} formal comparisons" in action
    assert "Omitted-term controls detected 5" in action
    print("Action counts checked for both parities in", layers, "layers.")
    assert "733 determinant evaluations" in log("grid215")
    print("Ranks, last three offsets, partition counts and short kernels checked.")

    # Read the table from the English source. Compare its coefficients
    # with the computed factor and with the separate integer-grid input.
    import ast
    import sympy as sp
    tex = read("paper.tex")
    table = EN.findall(tex)[53]
    values = [[int(n) for n in row.split("&")[1:]] for row in
              re.findall(r"m\^\d(?:&\d+){4}", table)]
    assert len(values) == 7 and all(len(r) == 4 for r in values)
    tree = ast.parse(read("code/grid215.py"))
    expected = [ast.literal_eval(node.value) for node in tree.body
                if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == "R"]
    assert expected == [list(map(tuple, values))]
    # Parse only the numeric coefficient terms printed by seed215.py.
    line, = [s[4:] for s in log("seed215").splitlines() if s.startswith("R = ")]
    assert re.fullmatch(r"[0-9mp* +]+", line)
    m, p = sp.symbols("m p")
    factor = sum(v*m**i*p**j for i, row in enumerate(values) for j, v in enumerate(row))
    assert sum(v > 0 for row in values for v in row) == 22
    assert str(factor) == line
    print("Table (54) agrees with the symbolic determinant and the interpolation input.")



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
        assert characters(TITLE.split(" — ")[-1].replace(">=", "≥")) in first
        assert "v3.215" in first and DOI in first and characters(keys) in first
        combined = characters("\n".join(texts))
        assert all("PREPRINT" in page and "RESEARCH DRAFT" not in page for page in texts)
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
    cross_read(read)
    print(f"English and Japanese sources agree on {EQUATIONS} numbered equations.")
    print(f"{THEOREMS} theorem environments, {len(meta[1])} reference and nine study logs checked.")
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
