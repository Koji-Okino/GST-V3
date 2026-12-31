"""Optional predecessor check. Run python -B code/priors138.py PATH_TO_PRIORS."""

import limit
import csv
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors138.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    119: (23, 25507250, 49, 48, '6d58e503ab689aab181d8c42a62869d48547d7e5dc0fef899ed239b5f6d201a3'),
    129: (24, 25560048, 49, 50, 'dfb3ba20808435f6d45e0594c24ad41bf3f963d65c6bb4eba9330a449a2f93a3'),
    136: (25, 25567964, 65, 50, '38b600b55846a832ca9463a56ba19fff2b1a53990b0ca10de8b78b57360867ed'),
    137: (25, 25568004, 51, 42, '61f474acc9f07cdb836ab44589167a7622627c6bdab5fd8a25844e4b64091f3a'),
}
copies = {
    119: {'data/orbits.tsv': 'data/orbits119.tsv'},
    137: {p:p for p in ('data/slices137.json', 'code/endpoint137.py', 'code/simple137.py',
                        'code/cubic135.py', 'code/dense135.py')},
}
en = {}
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
        for member, local in copies.get(v, {}).items():
            assert z.read(member) == (root / local).read_bytes(), (v, local)
    doi = f"10.5281/zenodo.{number}"
    assert meta.split("\n\n", 1)[0].splitlines() == [
        f"Version: v3.{v}", f"Publication date: 2026-12-{day}", "Resource type: Preprint",
        f"DOI: {doi}", "Creator: Okino, Koji", "Affiliation: SD Lab LLC",
        "ORCID: 0009-0003-9273-9813",
    ]
    assert re.findall(r"^## (.*)$", meta, re.M) == ["Title", "Description", "Keywords", "References"]
    _, title, description, keywords, references = re.split(r"\n\n## [^\n]+\n\n", meta)
    assert description.strip() and title.startswith(f"Generative Structural Theory v3.{v} — ")
    assert keywords.strip() and references.startswith("1. ")
    for text in ("pdftitle={" + title + "}", "pdfkeywords={" + keywords + "}",
                 "pdfauthor={Koji Okino}", "pdfsubject={DOI " + doi + "}",
                 "SD Lab LLC", "0009-0003-9273-9813", f"{day} December 2026"):
        assert text in en[v], (v, text)
    assert doi in ja and f"2026年12月{day}日" in ja
    displays = re.findall(r"\\\[\n(.*?)\n\\\]", en[v], re.S)
    assert len(displays) == size and displays == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
    for i, line in enumerate(displays, 1):
        assert line.endswith(r"\tag{" + str(i) + "}"), (v, i)
    print(f"v3.{v} verified ZIP, {count} internal hashes, metadata, {size} bilingual displays.")

assert "The archive checks their fourteen orbits" in en[119]
assert "In particular $1,u^4,v^4$ are pairwise distinct." in en[129]
assert "Every complex scale fiber with $h_1=0$ has length at most two." in en[136]
assert "The product of the twelve split factors is squarefree." in en[137]
assert "Both bounds include nonreduced fibers." in en[137]
with (root / 'data/orbits119.tsv').open(encoding='utf-8', newline='') as f:
    orbits = list(csv.DictReader(f, delimiter='\t'))
assert len(orbits) == 14
ids = []
for orbit in orbits:
    rows = list(map(int, orbit['rows'].split(',')))
    assert rows[0] == int(orbit['representative']) and len(rows) == int(orbit['size'])
    ids.extend(rows)
assert sorted(ids) == list(range(1, 49))
print("Located cited results and checked the partition of 48 orders into 14 orbits.")
print("Byte identity confirmed for the orbit table, the two-slice table and four scripts.")
print("Totals", sum(t[2] for t in records.values()), "internal hashes and",
      sum(t[3] for t in records.values()), "paired displays.")
