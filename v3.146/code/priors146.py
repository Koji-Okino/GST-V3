"""Optional predecessor check. Run python -B code/priors146.py PATH_TO_PRIORS."""

import limit
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors146.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    121: (23, 25507522, 63, 66, 'aab04a8fb6468ea955edc57397339b669cea5611f3830602f1e02ab17f5d0146'),
    142: (25, 25603195, 44, 56, 'a8738a085d9865b4a01cb55b29fea661101c4d80abbc4b0098b39caf69e50c25'),
    144: (25, 25603243, 37, 42, 'bca6e1fb43debacc88ba50e6412d4bccc8928881dd05288384c2a28c016559dc'),
    145: (26, 25603261, 35, 51, '0fd9488c98a0e06af2bd51e99c69b2ad16fb9da0aed7c3a1deed00104f86036d'),
}
copies={v: () for v in records}
copies[145]=('code/limit.py','code/manifest.py','code/unit145.py','code/projection145.py',
             'code/quartic145.py','code/fixed145.py','data/profiles143.txt')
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
        for local in copies[v]:
            assert z.read(local) == (root / local).read_bytes(), (v, local)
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

    eq[v] = dict(enumerate(displays, 1))

# Locate prior inputs. These checks identify statements, not their proofs.
assert 'every geometric scale fiber has length at most three, including nonreduced fibers' in en[121]
assert r'(1+u^2)x+(1-2u)p=(1+v^2)y+(1-2v)q' in eq[121][4]
assert all(x in eq[121][6] for x in (r'D&=qR-',r'E&=pS-'))
assert r'A\wedge G' in eq[142][7]
assert 'Q<0' in eq[144][27] and 'c_P-c_Q' in eq[144][30]
assert r'\Gamma(1/(v^2y))' in eq[145][37]
assert r'\operatorname{rank}\mathcal K' in eq[145][13]
assert '10940&10317&623' in eq[145][50]
for v in records:
    with ZipFile(base / f"GST_v3.{v}_distribution.zip") as z:
        name=z.read("ZENODO.md").decode("utf-8").split("## Title\n\n")[1].splitlines()[0]
        assert name in (root/'ZENODO.md').read_text('utf-8')
print('Located the cited input formulas. All four titles match.')
print('179 manifest entries, 215 bilingual displays and 7 inherited file comparisons.')
