"""Optional predecessor check. Run python -B code/priors137.py PATH_TO_PRIORS."""

import limit
import json
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors137.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    129: (24, 25560048, 49, 50, 'dfb3ba20808435f6d45e0594c24ad41bf3f963d65c6bb4eba9330a449a2f93a3'),
    130: (24, 25560087, 41, 64, '2c3f7329c0c693e411a34c005d8f5f902b3eb4b537959c4f783864e47336e392'),
    133: (24, 25560155, 45, 64, '1f2e7b8869148fee0a958170b04b2240b3a1bf7a27e5531121af09fa3e2ca732'),
    134: (24, 25560176, 43, 63, '49ddcf9fff6f6d309c303373f404b10a211ad9793cae670eb6730f7d07a7d160'),
    135: (25, 25560200, 42, 62, 'd06a00e6441ae67580b24f046c904562a0d2e3fb7ed04f080db27c2141e59d0b'),
    136: (25, 25567964, 65, 50, '38b600b55846a832ca9463a56ba19fff2b1a53990b0ca10de8b78b57360867ed'),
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
        if v == 136:
            for name in ("data/orders136.json", "code/cubic135.py"):
                assert z.read(name) == (root / name).read_bytes(), name
            orders = json.loads(z.read("data/orders136.json"))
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


assert "The quadratic split $F$ has two nonreal conjugate roots." in en[133]
assert "a real root of $H$ or $J$ forces exactly six marks." in en[134]
assert "At least five quadratic splits have nonreal conjugate roots." in en[134]
assert "With one double split root, there are exactly six real marks." in en[136]
assert "Every complex scale fiber with $h_1=0$ has length at most two." in en[136]
assert "The space over" in en[129] and "has dimension three." in en[129]
assert "165 primitive vectors" in en[135]
assert "rank" in eq[130][25]
assert len(orders)==12
old=en[136].split(r'\sect{Reconstruction')[0].split('Reading backwards')[-1]
assert sorted(re.findall(r"\\mathtt\{([A-Za-z]+)\}",old))==sorted(w for _,w,d in orders)
print("Cited statements, inherited cubic generator and twelve input orders located.")
current=(root/'paper.tex').read_text('utf-8')
displays=re.findall(r"\\\[\n(.*?)\n\\\]",current,re.S)
current_eq=[None]+[x.split(r'\tag{')[0].strip() for x in displays]
mapping=[(1,136,1),(2,136,2),(30,129,18)]+[(j+3,130,j) for j in range(21,26)]
for new,v,old in mapping:
    assert current_eq[new]==eq[v][old]
assert sorted(re.findall(r"\\mathtt\{([A-Za-z]{6})\}",current_eq[3]))==sorted(w for _,w,d in orders)
new_refs = (root/'ZENODO.md').read_text('utf-8').split('## References\n\n')[1].strip()
assert new_refs.splitlines() == [f'{j}. {cite[n]}' for j,n in enumerate(records,1)]
print('Eight inherited displays, table (3) and all six citations match.')
print('Totals',sum(t[2] for t in records.values()),'internal hashes and',sum(t[3] for t in records.values()),'paired displays.')
