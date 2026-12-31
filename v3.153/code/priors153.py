"""Optional predecessor check. Run python -B code/priors153.py PATH_TO_PRIORS."""

import limit
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors153.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    140: (25, 25583375, 45, 57,
          "d17efe22c5eaca867916bda4efcf3125328a869cea1cb29c69ff9d1861efed4c"),
    143: (25, 25603211, 54, 40,
          "f5a37bd36150896c7a88a610169481ec013a921d4bd06fbebca1ed7aa58b21c6"),
    148: (26, 25626456, 40, 39,
          "c1bb1177187667491ce4b1b821fb0cdc6d1df9fbc0416c3efd25fa15216c393d"),
    151: (26, 25626492, 39, 55,
          "29e739c658508af6384c46985fe285912cbd946971c4084ced8a77fa996a5239"),
    152: (26, 25626511, 38, 33,
          "39180500766d5bd853c532437cc64fc2ac9bc7450e3f2841cf3ce0fd11740846"),
    141: (25, 25603172, 38, 59,
          "f398b1125513aa4ef9a71513a8503ad41e052e9bae96aa15982cb61d64c398e5"),
}
copies = (
    "code/alternate_scale149.py", "code/scale148.py", "code/scale149.py",
    "code/scale151.py", "code/scale152.py", "code/limit.py", "code/manifest.py",
    "data/profiles143.txt", "data/allocations152.txt", "data/pencils152.txt",
)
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
        if v == 143:
            profiles = z.read("data/profiles143.txt")
            assert len(set(profiles.splitlines())) == 964
        if v in (151, 152):
            assert z.read("data/profiles143.txt") == profiles
        if v == 152:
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

# Identify cited inputs. This check does not reprove the previous results.
assert r"\deg\gcd_{i<j<k}" in eq[140][1] and r"\le18" in eq[140][1]
assert "Every geometric scale fiber of (1)--(3) has length at most two." in en[143]
assert "964 candidate profiles up to relabelling." in en[143]
assert r"\deg C&1&1&2&1&2&2&2&1&2&1&2&2" in eq[143][1]
assert r"HKN-GJO&=\lambda IL" in eq[143][2] and r"[I_0:L_0:L_1:I_1]" in eq[143][3]
assert r"K_0\ne0" in en[148] and "K_0=" in eq[148][18]
assert "x&=4+(2u-1)m" in eq[148][19] and "y&=4+(2v-1)n" in eq[148][19]
assert r"(1-\xi)x+\xi q" in eq[148][20] and r"(1-\xi)p+\xi y" in eq[148][20]
assert "K_{01}=K_{02}=K_{12}=0" in eq[148][23] and r"\det T_2" in eq[148][24]
assert "Projection from every supported split is birational onto its image." in en[151]
assert r"u^2\ne v^2" in en[151]
assert r"L_a=\gcd" in eq[151][27] and r"\deg\rad\gcd" in eq[151][28]
assert r"If $\mathcal D$ has no real root, then $\deg\mathcal D\le16$." in en[152]
assert "If $uv=1$, every geometric scale fiber has length at most one." in en[152]
assert "u^{13}K_{01}" in eq[152][14] and "D_{146}" in eq[152][16]
assert "s^{19230}R_{146}" in eq[152][18] and "17308-134=17174" in eq[152][19]
assert r"\overline R_{146}=19085" in eq[152][20] and "157&144" in eq[152][23]
assert "54,548 allocations across all 964 profiles." in en[152]
assert "r_B=w_B-2c_B" in eq[152][25] and "2359&420&36&1" in eq[152][29]
assert "Exactly 32 centers in 32 profiles" in en[152]
assert "d=9-w_J" in eq[152][31] and "6&33321111&2&2" in eq[152][32]
assert "n_q b_q=ed-1" in eq[152][33] and r"R\mid P(a)" in eq[152][33]
assert "At equality the differences span a space of dimension four." in en[141]
assert r"\operatorname{ord}_P(F_i-F_j)" in eq[141][4]
assert r"\pmod {t^{m_P}}" in eq[141][5] and r"\sum_B w_B=18" in eq[141][6]
metadata = (root / "ZENODO.md").read_text("utf-8")
references = metadata.split("\n## References\n", 1)[1].strip().splitlines()
assert len(references) == len(records)
for j, v in enumerate(records, 1):
    expected = (f"{j}. Okino, K. (2026). {titles[v]}. SD Lab LLC. "
                f"DOI 10.5281/zenodo.{records[v][1]}")
    assert references[j-1] == expected, v
print("Located the cited input formulas. All six references match.")
print(sum(v[2] for v in records.values()), "manifest entries,",
      sum(v[3] for v in records.values()), "bilingual displays.")
print("The 964 profiles agree across v3.143, v3.151 and v3.152.")
print(len(copies), "unchanged files from v3.152 verified (7 code, 3 data).")
print("Verified both sextic centers with weights 33321111 and all 62232 allocation rows by file identity.")
