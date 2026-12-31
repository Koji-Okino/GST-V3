"""Optional predecessor check. Run python -B code/priors143.py PATH_TO_PRIORS."""

import limit
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors143.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    121: (23, 25507522, 63, 66, 'aab04a8fb6468ea955edc57397339b669cea5611f3830602f1e02ab17f5d0146'),
    137: (25, 25568004, 51, 42, '61f474acc9f07cdb836ab44589167a7622627c6bdab5fd8a25844e4b64091f3a'),
    139: (25, 25583365, 48, 55, 'be42d9ff959195c8d11d10ba244e21bf2ed7274d331f4d4fada3180ef5c00639'),
    140: (25, 25583375, 45, 57, 'd17efe22c5eaca867916bda4efcf3125328a869cea1cb29c69ff9d1861efed4c'),
    141: (25, 25603172, 38, 59, 'f398b1125513aa4ef9a71513a8503ad41e052e9bae96aa15982cb61d64c398e5'),
    142: (25, 25603195, 44, 56, 'a8738a085d9865b4a01cb55b29fea661101c4d80abbc4b0098b39caf69e50c25'),
}
# Exact inherited source and data files only. Typesetting and PDF checks
# are specific to each new version and are outside this comparison.
copies = {}
copies[121] = ('code/limit.py', 'code/manifest.py')
copies[137] = copies[121] + ('code/endpoint137.py',)
copies[139] = copies[137] + ('data/F139.json',)
copies[140] = copies[139] + ('code/corners140.py',)
copies[141] = copies[140] + ('code/weighted141.py',)
copies[142] = copies[141] + ('code/projection142.py', 'code/common142.py', 'code/boundary142.py',
                            'code/faces142.py', 'code/exceptional142.py',
                            'data/K142.json', 'data/profiles142.txt')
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
for a,b in ((2,20),(3,21)):
    def body(v,k):
        return ''.join(eq[v][k].split()).split(r'\tag{')[0].replace('&','').replace('{c|cc|cccccccccc}','{c|cccccccccccc}')
    assert body(121,a)==body(142,b), (a,b)
assert r'\text{rows}&6&36&13&55' in eq[137][33]
assert r'A_0(u,v)(X^iY^j)_{i+j\le9}=0' in eq[137][34]
assert r'F(u,v)=\frac{E(u,v)}{u^2-1}' in eq[139][43]
assert 'integral of bidegree $(322,326)$' in en[139]
assert r'B=\Phi(u)\Phi(v)(u-v)HH^*(u^2-1)' in eq[140][39]
assert r'0&0&21&59&4&25&63' in eq[140][52]
assert r'X\mapsto z^3X-2z-z^2' in eq[140][54]
assert r'\lambda p_{B(P)}' in eq[141][5]
assert r'\sum_B w_B=18' in eq[141][6]
assert r'(231,14,5)' in eq[141][50] and r'(60,14,13)&(58,14,11)' in eq[141][51]
assert 'leaving 968 candidates up to relabelling' in en[142]
assert r'P_i=F_j+F_k-F_4-F_5' in eq[142][8]
assert r'\det A_0=\Phi(u)\Phi(v)(u-v)HH^*(u^2-1)F' in eq[142][23]
assert r'\deg\mathcal Q_2&=188792' in eq[142][28] and r'\deg S&=241056' in eq[142][28]
assert '200739&601&200138&188673&218246' in eq[142][33]
assert r'\Sigma=\{0,\infty,g,g^\prime,1/2,-1,i,-i,1,1/3,-2\}' in eq[142][38]
assert '10&13&759' in eq[142][42] and '(1/2,b)&2b&6' in eq[142][44]
assert '(4,3,198)' in eq[142][46] and '(4,7,343)' in eq[142][48]
assert '294&359588607' in eq[142][49] and '1906-1382=524' in eq[142][56]
print("Split degrees and equations agree between v3.121 and v3.142.")
print("Cited profiles, original determinant, support and projection bounds located.")
print(sum(map(len,copies.values())),"source comparisons of",len(set(copies[142])),"inherited files agree.")
print("Totals",sum(t[2] for t in records.values()),"internal hashes and",
      sum(t[3] for t in records.values()), "paired displays.")
