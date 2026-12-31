"""Optional predecessor check. Run python -B code/priors154.py PATH_TO_PRIORS."""

import limit
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors154.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    151: (26, 25626492, 39, 55,
          "29e739c658508af6384c46985fe285912cbd946971c4084ced8a77fa996a5239"),
    152: (26, 25626511, 38, 33,
          "39180500766d5bd853c532437cc64fc2ac9bc7450e3f2841cf3ce0fd11740846"),
    153: (27, 25626538, 46, 48,
          "126fc1bfb851182ccb0a8ae985803ac55e323fe2c39fe0145f1ad074e9a6adfe"),
}
copies = ("code/limit.py", "code/manifest.py", "data/minimum153.txt",
          "data/profiles143.txt", "data/allocations152.txt", "data/pencils152.txt")
titles = {}
eq = {}
en = {}
for v, (day, number, count, size, fingerprint) in sorted(records.items()):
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
        if v == 151:
            profiles = z.read("data/profiles143.txt")
            assert len(set(profiles.splitlines())) == 964
        if v in (152,153):
            assert z.read("data/profiles143.txt") == profiles
        if v == 153:
            for local in copies:
                assert z.read(local) == (root / local).read_bytes(), local
            pens = z.read("data/pencils152.txt").decode("utf-8").splitlines()
            assert len(pens) == 32
            assert [p for p in pens if p.endswith(" 6 33321111 2")] == [
                "210001211333010 24 6 33321111 2",
                "211001111003133 25 6 33321111 2",
            ]
            assert len(z.read("data/allocations152.txt").splitlines()) == 62232
    doi = f"10.5281/zenodo.{number}"
    assert meta.split("\n\n", 1)[0].splitlines() == [
        f"Version: v3.{v}",
        f"Publication date: 2026-12-{day}",
        "Resource type: Preprint",
        f"DOI: {doi}",
        "Creator: Okino, Koji",
        "Affiliation: SD Lab LLC",
        "ORCID: 0009-0003-9273-9813",
    ]
    assert re.findall(r"^## (.*)$", meta, re.M) == [
        "Title",
        "Description",
        "Keywords",
        "References",
    ]
    _, title, description, keywords, references = re.split(r"\n\n## [^\n]+\n\n", meta)
    assert description.strip() and title.startswith(
        f"Generative Structural Theory v3.{v} — "
    )
    assert keywords.strip() and references.startswith("1. ")
    for text in (
        "pdftitle={" + title + "}",
        "pdfkeywords={" + keywords + "}",
        "pdfauthor={Koji Okino}",
        "pdfsubject={DOI " + doi + "}",
        "SD Lab LLC",
        "0009-0003-9273-9813",
        f"{day} December 2026",
    ):
        assert text in en[v], (v, text)
    assert doi in ja and f"2026年12月{day}日" in ja
    displays = re.findall(r"\\\[\n(.*?)\n\\\]", en[v], re.S)
    assert len(displays) == size and displays == re.findall(
        r"\$\$\n(.*?)\n\$\$", ja, re.S
    )
    for i, line in enumerate(displays, 1):
        assert line.endswith(r"\tag{" + str(i) + "}"), (v, i)
    print(
        f"v3.{v} verified ZIP, {count} internal hashes, metadata, {size} bilingual displays."
    )

    eq[v] = dict(enumerate(displays, 1))
    titles[v] = title

assert "Projection from every supported split is birational onto its image." in en[151]
assert "Exactly 32 centers in 32 profiles" in en[152] and "6&3322221&3&4" in en[152]
assert "Each of the two labelled profiles below has a unique real realization" in en[153]
assert "54,514 assignments" in en[153] and "43,788" in en[153]
meta=(root/"ZENODO.md").read_text("utf-8")
for i,v in enumerate(records,1):
    assert f"{i}. Okino, K. (2026). {titles[v]}. SD Lab LLC. DOI 10.5281/zenodo.{records[v][1]}" in meta
print("Three cited distributions, 123 internal hashes, 136 displays, six unchanged files.")
