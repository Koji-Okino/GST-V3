"""Optional predecessor check. Run python -B code/priors136.py PATH_TO_PRIORS."""

import limit
import json
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors136.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    121: (23, 25507522, 63, 66, "aab04a8fb6468ea955edc57397339b669cea5611f3830602f1e02ab17f5d0146"),
    130: (24, 25560087, 41, 64, "2c3f7329c0c693e411a34c005d8f5f902b3eb4b537959c4f783864e47336e392"),
    134: (24, 25560176, 43, 63, "49ddcf9fff6f6d309c303373f404b10a211ad9793cae670eb6730f7d07a7d160"),
    135: (25, 25560200, 42, 62, "d06a00e6441ae67580b24f046c904562a0d2e3fb7ed04f080db27c2141e59d0b"),
}
en, eq, refs, cite = {}, {}, {}, {}
for v, (day, number, count, size, fingerprint) in records.items():
    path = base / f"GST_v3.{v}_distribution.zip"
    assert sha256(path.read_bytes()).hexdigest() == fingerprint, path
    with ZipFile(path) as z:
        manifest = z.read("SHA256SUMS.txt").decode("utf-8").splitlines()
        sums = {name: h for h, name in (row.split("  ", 1) for row in manifest)}
        assert len(manifest) == len(sums) == count == len(z.namelist()) - 1
        assert set(sums) == set(z.namelist()) - {"SHA256SUMS.txt"}
        for name, h in sums.items():
            assert sha256(z.read(name)).hexdigest() == h, (v, name)
        meta = z.read("ZENODO.md").decode("utf-8")
        en[v] = z.read("paper.tex").decode("utf-8")
        ja = z.read("PROOF_ja.md").decode("utf-8")
        if v == 135:
            for name in ("data/orders135.json", "code/one135.py"):
                assert z.read(name) == (root / name).read_bytes(), name
            orders = json.loads(z.read("data/orders135.json"))
    doi = f"10.5281/zenodo.{number}"
    assert meta.split("\n\n", 1)[0].splitlines() == [
        f"Version: v3.{v}", f"Publication date: 2026-12-{day}", "Resource type: Preprint",
        f"DOI: {doi}", "Creator: Okino, Koji", "Affiliation: SD Lab LLC",
        "ORCID: 0009-0003-9273-9813",
    ]
    assert re.findall(r"^## (.*)$", meta, re.M) == ["Title", "Description", "Keywords", "References"]
    _, title, description, keywords, refs[v] = re.split(r"\n\n## [^\n]+\n\n", meta)
    assert description.strip() and title.startswith(f"Generative Structural Theory v3.{v} — ")
    cite[v] = f"Okino, K. (2026). {title}. SD Lab LLC. DOI {doi}"
    for text in ("pdftitle={" + title + "}", "pdfkeywords={" + keywords + "}",
                 "pdfauthor={Koji Okino}", "pdfsubject={DOI " + doi + "}",
                 "SD Lab LLC", "0009-0003-9273-9813", f"{day} December 2026"):
        assert text in en[v], (v, text)
    assert doi in ja and f"2026年12月{day}日" in ja
    displays = re.findall(r"\\\[\n(.*?)\n\\\]", en[v], re.S)
    assert len(displays) == size and displays == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
    eq[v] = {}
    for i, line in enumerate(displays, 1):
        tag = r"\tag{" + str(i) + "}"
        assert line.endswith(tag)
        eq[v][i] = line.removesuffix(tag).strip()
    print(f"v3.{v}: ZIP, {count} internal hashes, metadata, {size} bilingual displays OK")

assert cite[130] in refs[134] and cite[130] in refs[135] and cite[134] in refs[135]
assert "every geometric scale fiber has length at most three, including nonreduced fibers." in en[121]
assert r"On $\Omega$, a common zero of $F,G,H,L$ requires $tw\ne2$." in en[130]
assert r"For fixed $t,w$ the necessary scheme $\mathcal X$ below has fiber length at most one." in en[134]
assert "at most 24 signed orders" in en[135] and "At most 502 complex endpoint directions" in en[135]
print("Cross-references and cited statements located in all four predecessors.")

# Match the older ratio formulas after spelling out T and W and removing layout.
for i in range(33, 37):
    older = "".join(eq[130][i].split()).replace(r"\\&\hspace{1.6em}{}", "")
    newer = eq[134][i - 12].replace(r",\quad q_*=tw-2", "")
    newer = newer.replace("+tTD", "-t(1-t)D").replace("+wWDz", "-w(1-w)Dz")
    assert older == "".join(newer.split()), i
for item in (r"u=\frac{a}{2tDJ}", r"v=\frac{b}{2wDKz}"):
    assert item in eq[130][48] and item in eq[134][39]
for i in range(21, 27):
    assert eq[134][i] == eq[135][i + 8]
print("Four ratio displays, two recovery formulas and six scheme displays agree.")

assert len(orders) == 24
assert [word for _, word, _ in orders] == re.findall(r"\\mathtt\{([A-Za-z]+)\}", eq[135][16])
print("All 24 input words agree with v3.135 (16). orders135.json and one135.py match byte for byte.")

new = (root/'paper.tex').read_text('utf-8')
display = re.findall(r"\\\[\n(.*?)\n\\\]", new, re.S)
new_eq = [None] + [x.split(r'\tag{')[0].strip() for x in display]
for i in [1,2]:
    assert new_eq[i] == eq[135][i]
for i in range(15,24):
    assert new_eq[i] == eq[135][i+14]
for i,j in [(44,21),(46,22),(47,23),(48,24),(49,25)]:
    assert new_eq[i] == eq[130][j]
for item in (r"u=\frac{a}{2tDJ}", r"v=\frac{b}{2wDKz}"):
    assert item in new_eq[42]
new_refs = (root/'ZENODO.md').read_text('utf-8').split('## References\n\n')[1].strip()
assert new_refs.splitlines() == [f'{j}. {cite[n]}' for j,n in enumerate(records,1)]
print('Sixteen inherited displays, the two recovery formulas and all four citations checked in v3.136.')
