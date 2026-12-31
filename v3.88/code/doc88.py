"""Compare the two sources, the profile tables, PDF and registration metadata."""
import re
from rebuild import ROOT, PDF
import fitz

if not __debug__:
    raise RuntimeError("Enable assertions")

def read(name):
    return (ROOT/name).read_text(encoding="utf-8").strip()

tex, ja, zen = (read(f) for f in ("paper.tex", "PROOF_ja.md", "ZENODO.md"))
head, title, desc, keys, refs = re.split(r"\n\n## (?:Title|Description|Keywords|References)\n\n", zen)
assert re.findall("^## (.*)$", zen, re.M) == ["Title", "Description", "Keywords", "References"]
assert head.splitlines() == [
    "Version: v3.88", "Publication date: 2026-12-19", "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25361284", "Creator: Okino, Koji", "Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813"]
assert ja.endswith(refs) and len(refs.splitlines()) == 3
assert "54 candidate" in desc and "remains open" in desc
assert "At least eight of the ten pair factors" in desc
assert "unique real projective root of $D_1$" in tex
assert r"\(D_1\)" in ja.split("## 9")[1].split("## 10")[0]
assert "For $d=2$ we have" in tex and r"\(d=2\)" in ja.split("## 8")[1].split("## 9")[0]
ids = ["10.5281/zenodo." + d for d in ("25361284", "25361239", "25330052", "25327483")]
for doc in (zen, ja, tex):
    assert list(dict.fromkeys(re.findall(r"10\.5281/zenodo\.\d+", doc))) == ids
for i, ref in enumerate(refs.splitlines(), 1):
    assert ref.startswith(f"{i}. Okino, K. (2026). ")
    plain = ref.split(" (2026). ")[1].split(". SD Lab LLC.")[0]
    assert (r"\emph{" + plain.replace(" — ", " --- ") + "}") in tex
print("Metadata | seven fields, four headings and three references")

def displays(s):
    return re.findall(r"\\\[(.*?)\\\]", s, re.S)
assert len(displays(tex)) == 39 and displays(tex) == displays(ja)
labels = [str(i) for i in range(1, 40)]
assert re.findall(r"\\tag\{(\d+)\}", tex) == labels
sects = re.findall(r"^\\sect\{([^}]+)\}", tex, re.M)
assert len(sects) == 13 and re.findall(r"^## (\d+)", ja, re.M) == labels[:13]
print("Sources | 39 identical numbered displays, 13 sections in each language")

expected = [row.split()[0] for row in read("results/candidates.txt").splitlines()]
assert len(set(expected)) == len(expected) == 54
def table(s):
    found = re.findall(r"(?<!\d)\d{15}(?!\d)", s)
    assert sorted(found) == sorted(expected)
    for prefix in ("11000", "11100", "11110"):
        assert [p for p in found if p.startswith(prefix)] == [p for p in expected if p.startswith(prefix)]
table(tex.split(r"\sect{The 54")[1])
table(ja.split("## 13")[1])
with fitz.open(ROOT/PDF) as pdf:
    assert len(pdf) == 14
    assert "unique real projective root of D1" in " ".join(pdf[9].get_text().split())
    assert pdf.get_toc() == [[1, s, i] for i, s in enumerate(sects, 2)]
    m = pdf.metadata
    assert (m["title"],m["author"],m["subject"],m["keywords"]) == (title,"Koji Okino","DOI "+ids[0],keys)
    links = [link["uri"] for page in pdf for link in page.get_links()]
    assert links == ["https://orcid.org/0009-0003-9273-9813"] + ["https://doi.org/"+d for d in ids]
    fonts = {f[0] for page in pdf for f in page.get_fonts()}
    assert fonts and all(pdf.extract_font(i)[-1] for i in fonts)
    seen = []
    for pg in pdf:
        text = pg.get_text()
        assert all(t in text for t in ("v3.88", "PREPRINT", "19 December 2026", "SD Lab LLC"))
        for w in pg.get_text("words"):
            if w[2] > 525 and re.fullmatch(r"\(\d+\)", w[4]):
                if len(seen) < len(labels) and w[4] == "("+labels[len(seen)]+")":
                    seen.append(w[4][1:-1])
    assert seen == labels
    table(pdf[-1].get_text())
    print("PDF | 14 pages, 13 bookmarks, 5 external targets, 39 equation labels,",len(fonts),"embedded fonts")
print("Tables | 54 profiles in each source and PDF, in order within all three groups")
