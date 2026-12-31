"""Optional predecessor check. Run python -B code/priors145.py PATH_TO_PRIORS."""

import limit
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors145.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    121: (23, 25507522, 63, 66, 'aab04a8fb6468ea955edc57397339b669cea5611f3830602f1e02ab17f5d0146'),
    139: (25, 25583365, 48, 55, 'be42d9ff959195c8d11d10ba244e21bf2ed7274d331f4d4fada3180ef5c00639'),
    141: (25, 25603172, 38, 59, 'f398b1125513aa4ef9a71513a8503ad41e052e9bae96aa15982cb61d64c398e5'),
    142: (25, 25603195, 44, 56, 'a8738a085d9865b4a01cb55b29fea661101c4d80abbc4b0098b39caf69e50c25'),
    143: (25, 25603211, 54, 40, 'f5a37bd36150896c7a88a610169481ec013a921d4bd06fbebca1ed7aa58b21c6'),
    144: (25, 25603243, 37, 42, 'bca6e1fb43debacc88ba50e6412d4bccc8928881dd05288384c2a28c016559dc'),
}
copies={v: ('code/limit.py','code/manifest.py') for v in records}
copies[143]+= ('data/profiles143.txt',)
copies[144]+= ('data/profiles143.txt',)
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
assert 'HT=INV' in eq[139][33] and 'JT=ABKN' in eq[139][33]
assert r'h=[\xi^2]D=-K_0+h_1r' in eq[139][23]
assert 'hf=ra' in eq[139][26] and 'hg=rb' in eq[139][26]
assert r'\operatorname{ord}_P D' in eq[141][4]
assert 'A_i-P_i' in eq[142][9] and 'B_i-P_i' in eq[142][9]
assert '964' in eq[143][31] and 'cD' in eq[143][33]
assert r'4,5' in eq[143][39]
assert 'at most two, including nonreduced fibers' in en[143]
assert 'Q<0' in eq[144][27] and 'c_P-c_Q' in eq[144][30]
assert 'mC_*-c' in eq[144][37] and 'n(C_*' in eq[144][37]
assert '150&275&27&452' in eq[144][41] and '825' in en[144]
for v in records:
    with ZipFile(base / f"GST_v3.{v}_distribution.zip") as z:
        name=z.read("ZENODO.md").decode("utf-8").split("## Title\n\n")[1].splitlines()[0]
        assert name in (root/'ZENODO.md').read_text('utf-8')
print('Located the cited input formulas. All six titles match.')
print('284 manifest entries, 318 bilingual displays and 14 inherited file comparisons.')
