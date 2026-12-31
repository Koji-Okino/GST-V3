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
    "Version: v3.89", "Publication date: 2026-12-19", "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25361301", "Creator: Okino, Koji", "Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813"]
assert ja.endswith(refs) and len(refs.splitlines()) == 2
assert "25 candidate" in desc and "remains open" in desc
assert "at least nine of the ten pair factors" in desc
assert "W_e(x_j)-M/" in tex and "W_e(x_j)-M/" in ja
ids = ["10.5281/zenodo." + d for d in ("25361301", "25361284", "25327483")]
for doc in (zen, ja, tex):
    assert list(dict.fromkeys(re.findall(r"10\.5281/zenodo\.\d+", doc))) == ids
for i, ref in enumerate(refs.splitlines(), 1):
    assert ref.startswith(f"{i}. Okino, K. (2026). ")
    plain = ref.split(" (2026). ")[1].split(". SD Lab LLC.")[0]
    assert (r"\emph{" + plain.replace(" — ", " --- ") + "}") in tex
print("Metadata | seven fields, four headings and two references")

def displays(s):
    return re.findall(r"\\\[(.*?)\\\]", s, re.S)
assert len(displays(tex)) == 28 and displays(tex) == re.findall(r"\$\$(.*?)\$\$",ja,re.S)
labels = [str(i) for i in range(1, 28)]
assert re.findall(r"\\tag\{(\d+)\}", tex) == labels
sects = re.findall(r"^\\sect\{([^}]+)\}", tex, re.M)
assert len(sects) == 10 and re.findall(r"^## (\d+)", ja, re.M) == labels[:10]
print("Sources | 27 numbered displays plus one unnumbered identity, 10 sections per language")

expected = [tuple(row.split()) for row in read("results/candidates.txt").splitlines()]
assert len(set(expected)) == len(expected) == 25
def table(s):
    fields = re.findall(r"\d+|--|なし|–",s)
    seen=[]
    for i,k in enumerate(fields):
        if len(k)==15:
            p,q,m,n=fields[i:i+4]
            j=p[5:].find("0")
            if j<0:assert m in ("--","なし","–")
            else:assert m=="12 13 14 15 23 24 25 34 35 45".split()[j]
            assert int(fields[i-1])==p[:5].count("1")
            seen.append((p,q,n))
    assert seen==expected,seen
table(tex.split(r"\sect{The remaining")[1])
table(ja.split("## 10")[1])
# Compute the table of eight stages directly from all 54 profiles.
stages = {}
for line in read("results/stages.txt").splitlines():
    profile, *counts = line.split()
    assert profile not in stages and len(counts) == 8
    stages[profile] = list(map(int, counts))
    assert stages[profile] == sorted(stages[profile], reverse=True)
assert len(stages) == 54
totals = []
for index in range(8):
    by_d = [sum(row[index] for p, row in stages.items() if p[:5].count("1") == d)
            for d in (2, 3, 4)]
    totals.append(by_d + [sum(by_d), sum(row[index] > 0 for row in stages.values())])
def check_rows(section, sep):
    result = []
    for line in section.splitlines():
        values = [s.strip().rstrip("\\") for s in line.strip("|").split(sep)]
        if len(values) == 6 and all(re.fullmatch("[0-9,]+", s) for s in values[1:]):
            result.append([int(s.replace(",", "")) for s in values[1:]])
    assert result == totals, result
check_rows(tex.split("After step")[1].split(r"\bottomrule")[0], "&")
check_rows(ja.split("## 9．")[1].split("## 10．")[0], "|")

# Check the two degree vectors in (8) and reconstruct the rank lists in Section 4.
from itertools import combinations
pairs = ["".join(e) for e in combinations("12345", 2)]
splits = list("12345") + pairs
inputs = {p:q for p, q, n in map(str.split, read("data/input.txt").splitlines())}
special, = [p for p in inputs if p[5:].count("0")==2]
assert special == "111100021122223" and inputs[special] == "0000020202"
for labels_here, seq in ((splits, special), (pairs, inputs[special])):
    values = dict(zip(labels_here, seq))
    for key in labels_here:
        other = "".join(sorted(key.translate(str.maketrans("23", "32"))))
        assert values[key] == values[other]
with (ROOT/"data/products.txt").open() as stream:
    assert stream.readline().split() == ["1", "7", "14", "2", "4"]
word = "ABhhiiilGJJoFmL"
seq = [splits[ord(c.upper())-65] for c in word]
first = next(iter(inputs))
assert first == "110001123222121"
def invisible(A, e):
    return len(set(A).intersection(e)) != 1
assert [inputs[first][pairs.index(e)] for e in ("35", "24")] == ["0", "0"]
for A, w in zip(splits, map(int, first)):
    if w > seq.count(A):
        assert invisible(A, "35") == invisible(A, "24")
ranks = []
x, y = 7, 14
for step in (1, -1):
    stop = (step*(y-x)) % len(word)
    for e in ("35", "24"):
        assert all(not invisible(seq[j], e) for j in (x,y))
        ranks.append([3*t for t in range(1,stop)
                      if invisible(seq[(x+step*t)%len(word)],e)])
assert ranks == [[15], [3], [12,15,18,21], [3,6,9,21]]
for s in (tex, ja):
    assert word in s and first in s
    assert re.findall(r"\\langle([\d,]+)\\rangle", s) == [",".join(map(str,row)) for row in ranks]
    assert (r"2\leftrightarrow3" in s and r"12\leftrightarrow13" in s
            and r"24\leftrightarrow34" in s and r"25\leftrightarrow35" in s)
print("Examples | label exchange preserves both degree vectors, all four rank lists verified")

with fitz.open(ROOT/PDF) as pdf:
    assert len(pdf) == 11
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
        assert all(t in text for t in ("v3.89", "PREPRINT", "19 December 2026", "SD Lab LLC"))
        # A parenthesized number at the end of a prose line is a reference.
        # Equation tags occupy their own extracted line at the right margin.
        for block in pg.get_text("dict")["blocks"]:
            for ln in block.get("lines", []):
                value = "".join(z["text"] for z in ln["spans"]).strip()
                tag = re.fullmatch(r"\((\d+)\)", value)
                if tag and ln["bbox"][0] > 500:
                    seen.append(tag.group(1))
    assert seen == labels
    table(pdf[-1].get_text())
    matrix = pdf[9].get_text().split("Profiles\n")[1].split("The checker")[0]
    numbers = [int(s.replace(",","")) for s in matrix.splitlines() if re.fullmatch("[0-9,]+",s)]
    assert numbers == [n for row in totals for n in row]
    assert pdf[3].get_text().count("↔") == 4
    printed = re.findall("⟨([0-9, ]+)⟩",pdf[4].get_text())
    assert [[int(x) for x in s.split(",")] for s in printed] == ranks
    assert all("DRAFT" not in pg.get_text() for pg in pdf)
    print("PDF | 11 pages, 10 bookmarks, 4 external targets, 27 equation labels,",len(fonts),"embedded fonts")
print("Tables | eight stages and 25 profiles in each source and PDF, in order within all three groups")
