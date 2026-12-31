"""Optional predecessor check. Run python -B code/priors141.py PATH_TO_PRIORS."""

import limit
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors141.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    119: (23, 25507250, 49, 48, '6d58e503ab689aab181d8c42a62869d48547d7e5dc0fef899ed239b5f6d201a3'),
    137: (25, 25568004, 51, 42, '61f474acc9f07cdb836ab44589167a7622627c6bdab5fd8a25844e4b64091f3a'),
    139: (25, 25583365, 48, 55, 'be42d9ff959195c8d11d10ba244e21bf2ed7274d331f4d4fada3180ef5c00639'),
    140: (25, 25583375, 45, 57, 'd17efe22c5eaca867916bda4efcf3125328a869cea1cb29c69ff9d1861efed4c'),
}
copies = {139: {p:p for p in ('code/bivariate139.py','code/endpoint137.py','code/limit.py','code/manifest.py','data/F139.json')},
          137: {'code/endpoint137.py':'code/endpoint137.py'},
          140: {p:p for p in ('code/corners140.py','code/bivariate139.py','code/endpoint137.py','code/limit.py','code/manifest.py','data/F139.json')}}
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

    current=(root/'ZENODO.md').read_text(encoding='utf-8')
    assert f"{title}. SD Lab LLC. DOI {doi}" in current
assert 'HKN-GJO' in en[119] and 'AIO-BLN' in en[119]
assert "We have 26 polynomials" in en[137] and "55" in en[137]
assert 'a greatest common divisor of degree at most 212' in en[139]
assert r'K_0\mathcal F_0(\mathcal J_0-\mathcal G_0)' in en[139]
assert r'\deg\mathcal Q=209312' in en[139]
assert '190790' in en[140] and 'xy' in en[140] and '188792' not in en[140]
assert r'\deg\gcd_{i<j<k}' in en[140] and r'\le18.' in en[140]
print("Cited titles, DOIs and selected statements located.")
print(sum(map(len,copies.values())),"source comparisons of six inherited files agree.")
print("Totals",sum(t[2] for t in records.values()),"internal hashes and",
      sum(t[3] for t in records.values()), "paired displays.")
