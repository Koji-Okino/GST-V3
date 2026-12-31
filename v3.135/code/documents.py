"""Verify bilingual display alignment and the bibliographic record."""

import limit
import re, hashlib
from pathlib import Path

root = Path(__file__).resolve().parents[1]
en, ja, meta = [
    (root / n).read_text("utf-8") for n in ("paper.tex", "PROOF_ja.md", "ZENODO.md")
]
eq = re.findall(r"\\\[\n(.*?)\n\\\]", en, re.S)
assert eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S) and len(eq) == 62
assert all(a.endswith(r"\tag{" + str(i) + "}") for i, a in enumerate(eq, 1))
assert (
    hashlib.sha256("\n\n".join(eq).encode()).hexdigest()
    == "62cfeeb87b4bae34b9e3ba57659c7471569c7764a7e34d2e840c99d955b029e4"
)
assert (
    en.count(r"\sect{") == 4
    and en.count(r"\section{\textcolor{ink}{\sffamily One double split}}") == 1
)
assert re.findall(r"^## (\d+)　", ja, re.M) == list("12345")
assert re.findall(r"\\key\{Theorem (\d+)\.\}", en) == list("123")
assert re.findall(r"\*\*定理(\d+)\.\*\*", ja) == list("123")
assert "PREPRINT" in en and "確定版" in ja
assert "25 December 2026" in en and "2026年12月25日" in ja
assert r"\key{Proposition 1.}" in en and "**命題1.**" in ja
for token in (
    "24-6=18",
    "11266",
    "3768",
    "2025",
    "3199",
    "(35,53,60)",
    "2794",
    "502/2=251",
    r"3\cdot502=1506",
    r"8\cdot1+2\cdot6+10\cdot2+12\cdot4&=88",
):
    assert token in en and token in ja
assert meta.split("\n\n", 1)[0].splitlines() == [
    "Version: v3.135",
    "Publication date: 2026-12-25",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25560200",
    "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813",
]
assert "10.5281/zenodo.25560200" in en and "10.5281/zenodo.25560200" in ja
assert re.findall(r"^## (.*)$", meta, re.M) == [
    "Title",
    "Description",
    "Keywords",
    "References",
]
assert "pdftitle={" + meta.split("## Title\n\n")[1].splitlines()[0] + "}" in en
kw = meta.split("## Keywords\n\n")[1].splitlines()[0]
assert "pdfkeywords={" + kw + "}" in en and len(kw.split(", ")) == 6
ab = en.split(r"\subhead{Abstract}")[1].split(r"\section{")[0].strip()
assert (
    ab.replace("$", "").replace(chr(92), "")
    == meta.split("## Description\n\n")[1].split("\n\n## Keywords")[0]
)
refs = meta.split("## References\n\n")[1].strip().splitlines()
assert len(refs) == len(set(refs)) == 3
for i, line in enumerate(refs[:2], 1):
    assert line.startswith(str(i) + ". Okino, K. (2026). ") and line in ja
    body, doi = line[3:].split("DOI ")
    assert "[" + str(i) + "] " + body.replace("—", "---") + r"\bref{" + doi + "}" in en
link = "https://doi.org/10.1007/BF01075595"
assert refs[2].startswith("3. Bernshtein, D. N. (1975). ") and refs[2].endswith(link)
assert refs[2].replace(link, "[" + link + "](" + link + ")") in ja
assert (
    "[3] " + refs[2][3:].replace("–", "--").replace(link, r"\url{" + link + "}") in en
)
print(
    "Matched 62 displays, 5 sections, 3 theorems, abstract, metadata and 3 references."
)

# Optional comparison with the cited GST distributions.
import sys, zipfile

archives = [
    (130, "2c3f7329c0c693e411a34c005d8f5f902b3eb4b537959c4f783864e47336e392"),
    (134, "49ddcf9fff6f6d309c303373f404b10a211ad9793cae670eb6730f7d07a7d160"),
]
assert len(sys.argv) in (1, 2)
if len(sys.argv) == 2:
    base = Path(sys.argv[1])
    for i, (n, sha) in enumerate(archives, 1):
        path = base / f"GST_v3.{n}_distribution.zip"
        assert hashlib.sha256(path.read_bytes()).hexdigest() == sha, path
        with zipfile.ZipFile(path) as z:
            record = z.read("ZENODO.md").decode("utf-8")
            title = record.split("## Title\n\n")[1].splitlines()[0]
            doi = re.search(r"^DOI: (.+)$", record, re.M)[1]
            assert (
                refs[i - 1] == f"{i}. Okino, K. (2026). {title}. SD Lab LLC. DOI {doi}"
            )
            sums = {
                name: h
                for h, name in (
                    s.split("  ")
                    for s in z.read("SHA256SUMS.txt").decode("utf-8").splitlines()
                )
            }
            assert set(sums) == set(z.namelist()) - {"SHA256SUMS.txt"}
            for name, h in sums.items():
                assert hashlib.sha256(z.read(name)).hexdigest() == h, name
            print(
                "v3." + str(n),
                len(sums),
                "internal hashes and external ZIP digest agree.",
            )
            assert "Bernshtein" in record and link in record
            if n == 130:
                assert "103200/120=860" in z.read("paper.tex").decode("utf8")
            if n == 134:
                assert (
                    z.read("data/orders134.json")
                    == (root / "data/orders134.json").read_bytes()
                )
                formulas = re.findall(
                    r"\\\[\n(.*?)\n\\\]", z.read("paper.tex").decode(), re.S
                )

                def body(line):
                    return line.split(r"\tag{")[0].strip()

                pairs = (
                    [(i, i) for i in (1, 2, 3)]
                    + [(j + 8, j) for j in range(21, 27)]
                    + [(j + 2, j) for j in (40, 41, 42)]
                )
                assert all(body(eq[h - 1]) == body(formulas[t - 1]) for h, t in pairs)
                print("35 input words and", len(pairs), "inherited displays agree.")
                common = sorted(
                    s
                    for s in z.namelist()
                    if (root / s).is_file() and z.read(s) == (root / s).read_bytes()
                )
                print("Unchanged files at matching paths", common)
