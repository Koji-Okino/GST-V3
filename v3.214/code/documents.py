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
DOI = '10.5281/zenodo.25860691'
TITLE = 'Generative Structural Theory v3.214 — Mass Derivatives and Rank Series at Mixed Gaps'
STUDIES = ('augmented214', 'integral214', 'fiber214', 'products214', 'upper214', 'cross214', 'fields214', 'second214')
PAGES = 33
BOOKMARKS = [[1, 'The correction and its moment model', 2], [1, 'Detection at the first odd weight', 5], [1, 'Products on the two split clusters', 12], [1, 'From derivatives to the correction', 17], [1, 'An upper bound from coincident variables', 19], [1, 'Position changes and the missing weights', 24], [1, 'One exceptional set for all weights', 29], [1, 'Evidence and open questions', 32]]
EQUATIONS = 58
THEOREMS = 6
EQUATION_HASH = 'eda08bc5e6fc8096b91be17043695ae826206e7a477c02b2b40e910902c64555'
RAW_HASH = 'da7ceaf91f539e7d408658ea961b98ffa9e90006f1f684559137512ac6c70fca'
PDF_HASH = 'dc6b92b6dad530baef1a7149c6f0e926805df2407b7d242c163eb75ff832560a'
SOURCES = {'paper.tex': '6a03e66412b4a4af84237a441f24c075b5e2b6ed705388e648eb2fbb401b20f3', 'PROOF_ja.md': 'c179e29f73c6b9503805f0acd8bdda1dd50596c58ac410e7baabc5d89ae8b262', 'ZENODO.md': '7cbed7e0bc7c57ead2a24497320d01abbaa8e48f2eec51e59dc52ecc9b4b7419'}
LOGS = {'augmented214': '2684280d6f5cd3c3a4d8e7b2751af31bfd0d592d1e17a3cfcbb0e9aa260fa99e', 'integral214': '5d6a9c86a55d34021615cfbb8f32efda2e761c816a2e38a10298f60e3fa44028', 'fiber214': '2acee09c713e9ba552929d666378a6a7319296e77ea1efb066eb2a4da44b4fcd', 'products214': '491f77f133d834f4d4754d369124388772993dad2ee9239ab02fc6ed2405a6fb', 'upper214': 'bd8fa7481abcd8da9b0d40e8836dbf8920f709bbad606327f23f18b6d9556d88', 'cross214': 'f376f0be529304b335b6e35ea84c6ea1dea183f5e5dbd402dc82a53663ac84be', 'fields214': 'eb32a48a88cd7715c07e0392214ddbc60e31b67c62df7a746f1858d38618d6cf', 'second214': '1bcca3015adbd2f15098b931a39cd785b334353f20bda4f26b7d0282348388f6'}
EN = re.compile('\\\\begin\\{equation\\}(.*?)\\\\end\\{equation\\}', re.S)
JA = re.compile('\\$\\$((?:(?!\\$\\$).)*?)\\\\tag\\{(\\d+)\\}\\s*\\$\\$', re.S)
# END RELEASE DATA
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
COMMAND = "python -B code/replay.py --full"
HEADER = f"""Version: v3.214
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


HEIGHT_TEST = r"""
 \widehat Q_p(M)=
 \begin{cases}
 Q_p(M) & Q_p(M)\ne0,\\
 \operatorname{lc}_c E_{M,p} & Q_p(M)=0 .
 \end{cases}
"""


def height_test(tex, ja):
    for source in (tex, ja):
        doc = compact(source)
        assert doc.count(compact(HEIGHT_TEST)) == 1
        assert compact(r"H\nmid \widehat Q_p(M)") in doc
        assert compact(r"Q_p(2p)=0") in doc
        assert compact(r"H>|\widehat Q_p(M)|>0") in doc


def metadata(tex, ja, readme, meta):
    assert re.findall(r"^## (.*)$", meta, re.M) == [
        "Title", "Description", "Keywords", "References"]
    parts = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
    assert len(parts) == 5
    header, title, description, keys, bibliography = parts
    assert header == HEADER and title == TITLE and "v3.214" in title
    assert description.endswith("\n\n"+REPOSITORY)
    abstract = description[:-(len(REPOSITORY)+2)]
    assert abstract.strip() and REPO not in abstract
    assert "," in keys and compact(keys) in compact(tex)
    assert compact(title) in compact(tex) and compact(title) in compact(readme)
    assert all(DOI in s for s in (tex, ja, readme))
    assert COMMAND in tex and COMMAND in readme and COMMAND in ja
    assert "PREPRINT" in tex and "Final distribution" in readme
    assert "DRAFT" not in tex and "research_draft" not in readme
    assert "For each fixed p >= 3 and M >= 2p" in abstract
    assert PDF in readme and "GST_v3.214_distribution.zip" in readme
    assert "ten transcripts" in readme and "ten transcripts" in tex
    assert "upper214.py" in tex and "upper214.py" in ja and "upper214.py" in readme
    assert "Original typeset PDF SHA-256\n" + RAW_HASH in readme
    assert "Distributed PDF SHA-256\n" + PDF_HASH in readme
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
    assert len(STUDIES) == 8 and set(STUDIES) | {"documents","tamper214"} == set(replay["SCRIPTS"])
    for name in STUDIES:
        data = read("results/"+name+".log")
        assert data.strip() and digest(data.encode()) == LOGS[name], name


def cross_read(read):
    def rows(study):
        return read("results/"+study+".log").splitlines()
    a = [s for s in rows("fields214") if s.startswith("p ")]
    b = [s for s in rows("second214") if s.startswith("p ")]
    assert a == b and len(a) == 18
    numbers = [list(map(int, s.split("ranks ")[1].split())) for s in a]
    assert sum(map(len, numbers)) == 432 and sum(map(sum, numbers)) == 23685
    u = [tuple(map(int, s.split()[-5:])) for s in rows("upper214")[:-1]]
    v = [tuple(map(int, s.split()[-3:])) for s in rows("cross214")[:-1]]
    assert [(p, M, n) for p, M, L, n, d in u] == v
    assert sum(t[-1] for t in v) == 237926 and len(v) == 36
    expected = [tuple(s.split()[-7:]) for s in rows("augmented214")]
    assert len(expected) == 6
    for name in ("paper.tex", "PROOF_ja.md"):
        table = compact(EN.findall(read(name))[-1] if name.endswith(".tex")
                        else JA.findall(read(name))[-1][0])
        for p, eps, k, d, cols, r, aug in expected:
            assert "&".join([p,k,d,cols,r,aug]) in table
    print("Two prime rank lists, two partition counts and six cases of (58) checked.")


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
        assert "v3.214" in first and DOI in first and characters(keys) in first
        combined = characters("\n".join(texts))
        assert all("PREPRINT" in page and "DRAFT" not in page for page in texts)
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
    height_test(tex, ja)
    print("Two branches of the uniform height test agree in both sources.")
    meta = metadata(tex, ja, read("README.md"), read("ZENODO.md"))
    transcripts(read)
    cross_read(read)
    print(f"English and Japanese sources agree on {EQUATIONS} numbered equations.")
    print(f"{THEOREMS} theorem environments, {len(meta[1])} reference and eight study logs checked.")
    path = BASE/PDF
    assert list(BASE.rglob("*.pdf")) == [path] and digest(path.read_bytes()) == PDF_HASH
    original = inspect(path, meta)
    print(f"{PAGES} pages, {len(BOOKMARKS)} bookmarks, {len(original[0])} external links checked.")
    print("Replay command verified with two ASCII hyphens.")
    for path in args.builds:
        assert inspect(path, meta) == original, "Text, links, bookmarks or RGB differ: " + str(path)
        print(f"All {PAGES} pages agree in links, bookmarks, text and RGB at 100 and 200 dpi.")
        if args.strict:
            assert digest(path.read_bytes()) == RAW_HASH, (
                "Text and renderings match, but the build bytes differ. "
                "Use --strict only for byte-identical reference builds.")
            print("Original build hash verified.")


if __name__ == "__main__":
    main()
