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
DOI = '10.5281/zenodo.25859622'
TITLE = 'Generative Structural Theory v3.212 — Critical Length Ranks and Recovery across Lengths at Mixed Gaps'
STUDIES = ('mixed212', 'direct212', 'poles212', 'grid212', 'reflect212', 'bands212')
PAGES = 22
BOOKMARKS = [[1, 'The correction at a mixed gap', 2], [1, 'Interpolation at the critical length', 4], [1, 'When an intersection class disappears', 11], [1, 'Testing several lengths together', 13], [1, 'The missing dimension for even M', 15], [1, 'Four further weights above the boundary', 17], [1, 'At and below the boundary', 19], [1, 'Evidence and remaining questions', 21]]
EQUATIONS = 46
THEOREMS = 3
EQUATION_HASH = 'ad03bf9863fec06afff583ec3db26c17ff9b257bebc3495b0b3398eba9a71aed'
RAW_HASH = 'e795127fbaa3abe171d64e832f6fd9c2ffce5f0a38b023a29894525af6fa8c5b'
PDF_HASH = 'b5dd62cd823d9c2fc0be5fe4a2420ffb94ba6762d3bd985c631d0613f5344abc'
SOURCES = {'paper.tex': 'e6b275128e4f330a5ce50c9d70ec489ed4fea15830d8fca316cbb25204d60592', 'PROOF_ja.md': 'e496064b6e85f6fecbdace570cb846bf405928354ababfb75e64c210799fc1b1', 'ZENODO.md': '6ec791b25b8762f303f024540dc8d4aead5dea933fd8efcf7b80d9d8ec8dd38c'}
LOGS = {'mixed212': 'f18bdfbd948befba004973756fbf6ade6f7914240686b8aa475e53446e635de9', 'direct212': 'a51ab98ea921f1ede28c3fa10f4305e16a680598926f19a94e42dfc8a540694a', 'poles212': '33c4aa03776d1a77951634012585d6843cf18eae83a4ae0444f4885f1b5feac6', 'grid212': '6c92578c2eb4f3ee58cb1273e5579751f9b8754f297a5341628b378cc7ab8f43', 'reflect212': '1e81997b89f67f7fb74b9a73e34e081ebf3a2eda3d879822c099c45f0715e3ba', 'bands212': 'f453d9d4e75c5b5163ac26718cb6ef718afaf66d9ad9450278074633250e2e70'}
EN = re.compile('\\\\begin\\{equation\\}(.*?)\\\\end\\{equation\\}', re.S)
JA = re.compile('\\$\\$((?:(?!\\$\\$).)*?)\\\\tag\\{(\\d+)\\}\\s*\\$\\$', re.S)
# END RELEASE DATA
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
COMMAND = "python -B code/replay.py --full"
HEADER = f"""Version: v3.212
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
    assert header == HEADER and title == TITLE and "v3.212" in title
    assert description.endswith("\n\n"+REPOSITORY)
    abstract = description[:-(len(REPOSITORY)+2)]
    assert abstract.strip() and REPO not in abstract
    assert "," in keys and compact(keys) in compact(tex)
    assert compact(title) in compact(tex) and compact(title) in compact(readme)
    assert all(DOI in s for s in (tex, ja, readme))
    assert COMMAND in tex and COMMAND in readme and COMMAND in ja
    assert "PREPRINT" in tex and "Final distribution" in readme
    assert "research_draft" not in readme and "DRAFT" not in tex
    assert PDF in readme and "GST_v3.212_distribution.zip" in readme
    assert "eight transcripts" in readme and "eight transcripts" in tex
    assert "poles212.py" in tex and "poles212.py" in ja and "poles212.py" in readme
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
    assert len(STUDIES) == 6 and set(STUDIES) | {"documents","tamper212"} == set(replay["SCRIPTS"])
    for name in STUDIES:
        data = read("results/"+name+".log")
        assert data.strip() and digest(data.encode()) == LOGS[name], name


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
        assert "v3.212" in first and DOI in first and characters(keys) in first
        combined = characters("\n".join(texts))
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
    print(f"English and Japanese sources agree on {EQUATIONS} numbered equations.")
    print(f"{THEOREMS} theorem environments, {len(meta[1])} references and six study logs checked.")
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
