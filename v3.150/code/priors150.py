"""Optional predecessor check. Run python -B code/priors150.py PATH_TO_PRIORS."""

import limit
import re
import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

if len(sys.argv) != 2:
    raise SystemExit("Usage: python -B code/priors150.py PATH_TO_PRIORS")
base = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
records = {
    149: (
        26,
        25626471,
        49,
        43,
        "be6f4bd69eadc46d940b764fc4b94fc058e45659bf0e239a12c465b59f9dee41",
    ),
    148: (
        26,
        25626456,
        40,
        39,
        "c1bb1177187667491ce4b1b821fb0cdc6d1df9fbc0416c3efd25fa15216c393d",
    ),
    147: (
        26,
        25626435,
        38,
        40,
        "1ff25c02702a0f93a9b4987213e47a386e055b16edc1c36e7a7a299288dbcf97",
    ),
    121: (
        23,
        25507522,
        63,
        66,
        "aab04a8fb6468ea955edc57397339b669cea5611f3830602f1e02ab17f5d0146",
    ),
    143: (
        25,
        25603211,
        54,
        40,
        "f5a37bd36150896c7a88a610169481ec013a921d4bd06fbebca1ed7aa58b21c6",
    ),
    146: (
        26,
        25626420,
        36,
        55,
        "50998856167172dde25834424a3f8328d8f3babb5f45d7973a0b291a40942920",
    ),
    145: (
        26,
        25603261,
        35,
        51,
        "0fd9488c98a0e06af2bd51e99c69b2ad16fb9da0aed7c3a1deed00104f86036d",
    ),
}
copies = {v: () for v in records}
copies[149] = [
    "code/alternate_scale149.py",
    "code/fixed145.py",
    "code/limit.py",
    "code/manifest.py",
    "code/packets147.py",
    "code/projection145.py",
    "code/quartic145.py",
    "code/scale148.py",
    "code/scale149.py",
    "code/trace146.py",
    "data/choices149.jsonl",
    "data/profiles143.txt",
]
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

# Locate prior inputs. These checks identify statements, not their proofs.
assert (
    "every geometric scale fiber has length at most three, including nonreduced fibers"
    in en[121]
)
assert r"(1+u^2)x+(1-2u)p=(1+v^2)y+(1-2v)q" in eq[121][4]
assert all(x in eq[121][6] for x in (r"D&=qR-", r"E&=pS-"))
assert "Every geometric scale fiber of (1)--(3) has length at most two." in en[143]
assert "2H^2" in eq[145][16] and "aZ-h^2c" in eq[145][38]
assert r"\delta^2(X_1X_2X_3)^2" in eq[146][15]
assert r"G/G_2=J/J_2=\Gamma" in eq[146][29]
assert "10940&10394&546" in eq[146][55]
assert r"X^tf=X^tg=0" in eq[147][21]
assert "every geometric scale fiber has length at most one" in en[147]
assert r"10940&10506&434" in eq[147][40]
assert r"ZC_\sigma+CZ_\sigma" in eq[146][48]
assert r"\operatorname{sgn}(\lambda-7/4)" in eq[147][18]
assert "1091&361&434&249" in eq[148][39] and "768" in eq[148][39]
assert "K_{01}" in en[148] and "Theorem 3." in en[148]
assert "361&173&249&119" in eq[149][43] and "855" in eq[149][43]
assert "n_3" in eq[149][4] and "n_1" in eq[149][9] and "T_2" in eq[149][13]
for v in records:
    with ZipFile(base / f"GST_v3.{v}_distribution.zip") as z:
        name = (
            z.read("ZENODO.md").decode("utf-8").split("## Title\n\n")[1].splitlines()[0]
        )
        assert name in (root / "ZENODO.md").read_text("utf-8")
print("Located the cited input formulas. All seven titles match.")
print("315 manifest entries, 334 bilingual displays and 12 inherited file comparisons.")
