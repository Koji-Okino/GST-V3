"""Optional predecessor check. Run python -B code/priors142.py PATH_TO_PRIORS."""

import limit
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors142.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    137: (25, 25568004, 51, 42, '61f474acc9f07cdb836ab44589167a7622627c6bdab5fd8a25844e4b64091f3a'),
    139: (25, 25583365, 48, 55, 'be42d9ff959195c8d11d10ba244e21bf2ed7274d331f4d4fada3180ef5c00639'),
    140: (25, 25583375, 45, 57, 'd17efe22c5eaca867916bda4efcf3125328a869cea1cb29c69ff9d1861efed4c'),
    141: (25, 25603172, 38, 59, 'f398b1125513aa4ef9a71513a8503ad41e052e9bae96aa15982cb61d64c398e5'),
}
# Exact inherited source and data files only. Typesetting and PDF checks
# are specific to each new version and are outside this comparison.
copies = {}
copies[137] = ('code/endpoint137.py', 'code/limit.py', 'code/manifest.py')
copies[139] = copies[137] + ('code/bivariate139.py', 'data/F139.json')
copies[140] = copies[139] + ('code/corners140.py',)
copies[141] = copies[140] + ('code/weighted141.py', 'data/profiles141.txt')
eq = {}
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

# Locate the inputs to the profile sieve, the original determinant, its
# projection and the extra row. This does not reprove prior theorems.
assert r'\Theta_0,\quad\Theta_1,\quad\Theta_2' in eq[137][31]
assert r'\text{rows}&6&36&13&55' in eq[137][33]
assert r'A_0(u,v)(X^iY^j)_{i+j\le9}=0' in eq[137][34]
assert r'\text{sum of row maxima}&-63&-63' in eq[137][37]
assert r'\omega(s)&=s(s+1)(2s-1)(s^2+1)L_6(s)' in eq[137][38]
assert r'\omega(u)^4\omega(v)^4' in eq[137][39] and '416-44=372' in eq[137][39]
assert r'F(u,v)=\frac{E(u,v)}{u^2-1}' in eq[139][43]
assert 'integral of bidegree $(322,326)$' in en[139]
assert 'a greatest common divisor of degree at most 212' in en[139]
assert r'\deg\mathcal R=322^2+326^2=209960' in eq[139][53]
assert r'\deg\mathcal Q=209312' in eq[139][54]
assert r'\deg\gcd_{i<j<k}' in en[140] and r'\le18.' in en[140]
assert r'B=\Phi(u)\Phi(v)(u-v)HH^*(u^2-1)' in eq[140][39]
assert r'\deg\mathcal Q=209312' in eq[140][45]
assert r'S_{324}\oplus S_{321}\longrightarrow S_{646}' in eq[140][49]
assert r'X\mapsto z^3X-2z-z^2' in eq[140][54]
assert all('&'+count in eq[141][17] for count in ('1054','1002','978'))
assert '000002222222220' in en[141]
assert r'x&=4+(2u-1)X' in eq[141][33] and r'q&=2v+1+(1+v^2)Y' in eq[141][33]
assert r'k(u,v)=\min(d(u,v),18)' in eq[141][34] and r'\le212' in eq[141][34]
assert r"\mathcal G_0=-5\big((2x-p)A'+5x^2\big)" in eq[141][35]
assert r"\mathcal J_0=5\big((2y-q)B'+5y^2\big)" in eq[141][35]
assert r"A'(J_0')^2+B'(G_0')^2-(A'+B'+H')G_0'J_0'=0" in eq[141][37]
assert r'\det A_0=B F' in eq[141][45]
assert r'V_1^{4730}(V_1-V_0)^{4075}(V_1+V_0)^{2660}V_0^{9055}' in eq[141][46]
assert r'L(MN)-L(M)-L(N)' in eq[141][48]
assert r'k(u,v)^2\le188792' in eq[141][58] and '$n_a=2k$' in en[141]
print("Cited profiles, matrix formulas, added equation and projection bounds located.")

# Verify the change of row against the archived generator and (35),(37)
# of v3.141. Compare the expanded integer polynomials before reduction.
import alternate142
from endpoint137 import z as u, v, X, Y, tests, mons

def coefficients(s,Z):
    x,p=4+(2*s-1)*Z,2*s+1+(1+s*s)*Z
    a=(s*s-1)*p*p+2*s*(1-s)*x*p-x*x
    return x,p,a,5*((2*x-p)*a+5*x*x)

x,p,A,minusG=coefficients(u,X)
y,q,B,J=coefficients(v,Y)
G=-minusG
H=A+B+2*((u*u+v*v)*x*y+p*y+q*x-(u+v)*p*q)
extra=A*J**2+B*G**2-(A+B+H)*G*J
old=[(name,f,a,b) for name,f in tests()
     for a,b in mons(9-max(sum(e[4:]) for e in f.to_dict()))]
alternate142.setup()
new=[(name,f,a,b) for name,f,ms in alternate142.polys for a,b in ms]
assert len(old)==len(new)==55
assert [j for j,(a,b) in enumerate(zip(old,new,strict=True)) if a!=b]==[9]
assert old[9][0]==new[9][0]=='theta2' and old[9][2:]==new[9][2:]==(0,0)
assert 25*new[9][1]==extra
print("Only row 10 of 55 changes. The new row times 25 matches v3.141 (37).")
print(sum(map(len,copies.values())),"source comparisons of",len(set(copies[141])),"inherited files agree.")
print("Totals",sum(t[2] for t in records.values()),"internal hashes and",
      sum(t[3] for t in records.values()), "paired displays.")
