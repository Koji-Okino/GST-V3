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
DOI = '10.5281/zenodo.25865578'
TITLE = 'Generative Structural Theory v3.216 — Rank Preservation in All Weights at Admissible Heights and Explicit Block Lifts'
STUDIES = ('ranks216', 'jack216', 'extension216', 'lift216', 'wick216', 'propagation216', 'short216')
PAGES = 33
BOOKMARKS = [[1, 'The specialization problem', 2], [1, 'Two bounds from block evaluations', 5], [1, 'Jack bases and the raw kernel', 8], [1, 'Translation and the longest partitions', 11], [1, 'The distance between the special positions', 16], [1, 'Right inverses from reflected columns', 22], [1, 'Shuffle products and fourth powers', 26], [1, 'Verification and limits', 30]]
EQUATIONS = 73
THEOREMS = 5
EQUATION_HASH = '49bd6ac912c91f10bfd0b7f5a6d634bf86cb97b700c853110a697b3e15d3bee5'
RAW_HASH = '539fb362291b29ae612316db09bc97c0c8c5b05c0b32323a5fe18609eaaeee28'
PDF_HASH = 'fbdd86e75c4b9e74845eb87e6b921d6da880b3a3e1f7a8760b9f75ce47841716'
SOURCES = {'paper.tex': '9a865b08b21c4fb766ea2274ea66d82e6bdd6f2750ceb5691be51a2e7e85a445', 'PROOF_ja.md': '10d65aa9391dcd270e6643f4d06e8786675633976c6fd2203dd43a647020cc5b', 'ZENODO.md': '82d56834b1fd98f6d7240be37e94f5004d98b0c15aff8ea3f49f5b8866619059'}
LOGS = {'ranks216': 'f2c4056737b3e71d88fb275ed48d8dd40e0954549af7497274f284c4e1c3fb86', 'jack216': 'f40b941709e6476ff9634e9b7407a0b4cd317971f0600fcac7efa5b62f5c75d2', 'extension216': 'a6b54ecd6cbc1c2fb1f383e26b03d31ccb292f997e308e0541c512268bed552d', 'lift216': '61e1808078d206ca31949646623c7a1e78bd95ced9f8d3c125fa05e8b40734e7', 'wick216': 'c02998fc7a1f51b3ddbd2e82ff249b4b02f0890de52a7a45e7fc86e4e0a58e7d', 'propagation216': '37947855e69ebf044e3cb38ca3f683d3a459f077303d7a3d70e66c5945ac3e5e', 'short216': 'a4cf6c12487ccd5ad7b4cf422997b96e0157a808a11ee512ecce67bedb28b912'}
EN = re.compile('\\\\begin\\{equation\\}(.*?)\\\\end\\{equation\\}', re.S)
JA = re.compile('\\$\\$((?:(?!\\$\\$).)*?)\\\\tag\\{(\\d+)\\}\\s*\\$\\$', re.S)
# END RELEASE DATA
REPO = "https://github.com/Koji-Okino/GST-V3"
ORCID = "0009-0003-9273-9813"
COMMAND = "python -B code/replay.py --full"
HEADER = f"""Version: v3.216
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
    assert tex.count(r"\begin{lemma}") == tex.count(r"\end{lemma}") == 3
    assert tex.count(r"\begin{proposition}") == tex.count(r"\end{proposition}") == 1
    assert tex.count(r"\begin{theorem}") == tex.count(r"\end{theorem}") == THEOREMS


def metadata(tex, ja, readme, meta):
    assert re.findall(r"^## (.*)$", meta, re.M) == [
        "Title", "Description", "Keywords", "References"]
    parts = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
    assert len(parts) == 5
    header, title, description, keys, bibliography = parts
    assert header == HEADER and title == TITLE and "v3.216" in title
    assert description.endswith("\n\n"+REPOSITORY)
    abstract = description[:-(len(REPOSITORY)+2)]
    assert abstract.strip() and REPO not in abstract
    assert "," in keys and compact(keys) in compact(tex)
    assert compact(title) in compact(tex) and compact(title) in compact(readme)
    assert all(DOI in s for s in (tex, ja, readme))
    assert COMMAND in tex and COMMAND in readme and COMMAND in ja
    assert "PREPRINT" in tex and "Final distribution" in readme
    assert PDF in readme and "GST_v3.216_distribution.zip" in readme
    assert all("r_k(M/H)=r_k^*=r_k^0" in compact(v) for v in (tex, ja, readme))
    assert "specialized, generic and limiting ranks" in description
    assert "first rank drop from 41 to 40 in weight 15" in description
    assert "2M+3" in description
    assert "nine transcripts" in readme and "nine transcripts" in tex
    for name in STUDIES:
        assert all(name+".py" in s for s in (tex, ja, readme))
    assert "Original typeset PDF SHA-256\n"+RAW_HASH in readme
    assert "Distributed PDF SHA-256\n"+PDF_HASH in readme
    refs = [r for r in bibliography.splitlines() if r.strip()]
    assert refs
    urls = {REPO, "https://orcid.org/"+ORCID, "https://doi.org/"+DOI}
    for i, ref in enumerate(refs, 1):
        assert ref.startswith(f"{i}. ")
        if " DOI " in ref:
            label, doi = ref.rsplit(" DOI ", 1)
            assert re.fullmatch(r"10\.5281/zenodo\.\d+", doi)
        else:
            label, doi = ref.rsplit(" https://doi.org/", 1)
            assert doi == "10.1016/0001-8708(89)90015-7"
        assert doi in tex and doi in ja
        assert compact(label.split(". ",1)[1]) in compact(tex.replace(r"$\ge$",">="))
        assert compact(ref) in compact(ja)
        urls.add("https://doi.org/"+doi)
    assert len(urls) == len(refs)+3
    for name, s in (("paper.tex", tex), ("PROOF_ja.md", ja), ("ZENODO.md", meta)):
        assert digest(s.encode()) == SOURCES[name], name + " digest mismatch"
    return keys, refs, urls


def transcripts(read):
    assert len(STUDIES) == 7 and set(STUDIES) | {"documents","tamper216"} == set(replay["SCRIPTS"])
    for name in STUDIES:
        data = read("results/"+name+".log")
        assert data.strip() and digest(data.encode()) == LOGS[name], name


def cross_read(read):
    def log(name):
        return read("results/"+name+".log")

    # Recompute the coefficients in (3) by series arithmetic.
    lines = log("ranks216").splitlines()
    n = total = 0
    for start in range(0,12,3):
        line = lines[start].split()
        p, M, H = map(int, line[3:6])
        assert (M-p-1)*H-2*M > max(M,H)
        top = int(line[-1])
        r = list(map(int, lines[start+1].split()[1:]))
        loss = list(map(int, lines[start+2].split()[1:]))
        assert len(r) == len(loss) == top+1
        phi = [0]*(top+1)
        for i in range(p+1):
            for j in range(p+1-i):
                for d in (0,3):
                    k = 4*i+6*j+d
                    if k > top:
                        continue
                    f = [0]*(top+1)
                    f[k] = 1
                    for h in [2]+list(range(1,i+1)):
                        for l in range(h,top+1):
                            f[l] += f[l-h]
                    phi = [a+b for a,b in zip(phi,f)]
        J = [0]+list(range(2,p+1))
        pi = [0]*(top+1)
        if M == 2*p:
            for offset in (0,1):
                for i in J:
                    for j in J:
                        if i < j or (i == j and offset):
                            for k in range(4*p+4+i+j+offset,top+1,2):
                                pi[k] += 1
        assert loss == pi and r == [a-b for a,b in zip(phi,pi)]
        total += sum(r)
        n += len(r)
    assert n == 106 and total == 8522
    assert "13 below 14" in log("ranks216")
    assert "rank 40 below 41" in log("ranks216")
    assert "P15 coefficient 420, all 41 primitive coefficients verified" in log("ranks216")
    assert log("short216").count("equality through degree 14, degree 15 raw 65/66 centered 20/21") == 2
    assert log("short216").count("leading dimensions K=4..9 41 11 7 4 2 0") == 2
    assert "c=6/13 leading dimensions K=4..9 41 11 7 4 2 1" in log("short216")
    assert "(40) recovers (46); direct (47)-(48) through order K+2 give (53)" in log("propagation216")
    residues = [int(s.split()[-1]) for s in lines if "det modulo 65521" in s]
    assert residues == [11217, 13750, 23440, 37029, 4860]
    for name in ("paper.tex", "PROOF_ja.md"):
        article = read(name)
        assert all(str(r) in article for r in residues)
    print("Laurent relation, five minors, two ideal deficits and direct propagation checked.")
    assert "Weights per model 50 product rows 883" in log("short216")
    assert "zero 4 nonzero 29" in log("propagation216")
    assert "block assignments 207462" in log("lift216")
    assert "coefficients 402" in log("wick216")
    assert log("jack216").count("Pieri products 890 translation rows 372") == 2
    assert [int(s.split()[-1]) for s in log("extension216").splitlines()
            if s.startswith("k ")] == [54,64,83]
    print("Series arithmetic verified", n, "ranks and", total, "pivots.")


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
        assert "v3.216" in first and DOI in first and characters(keys) in first
        combined = characters("\n".join(texts))
        assert all("PREPRINT" in page for page in texts)
        assert REPO in combined
        assert "rk(M/H)=r∗k=r0k" in characters(texts[1])
        for r in (11217, 13750, 23440, 37029, 4860):
            assert str(r) in texts[30]
        assert "Proposition 1" in texts[31]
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
