"""Compare bibliographic entries, abstracts and all numbered displays."""

import limit
from pathlib import Path
from itertools import combinations
from hashlib import sha256
import re

root = Path(__file__).resolve().parents[1]
src, ja, meta = [
    (root / k).read_text("utf-8") for k in ("paper.tex", "PROOF_ja.md", "ZENODO.md")
]
assert re.findall(r"^## (.+)$", meta, re.M) == [
    "Title",
    "Description",
    "Keywords",
    "References",
]
block, title, desc, keys, refs = re.split(r"\n\n## [^\n]+\n\n", meta.strip())
assert block.splitlines() == [
    "Version: v3.152",
    "Publication date: 2026-12-26",
    "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25626511",
    "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813",
]
assert title.startswith("Generative Structural Theory v3.152 — ")
for t in [
    "pdftitle={" + title + "}",
    "pdfkeywords={" + keys + "}",
    "pdfsubject={DOI 10.5281/zenodo.25626511}",
    "pdfauthor={Koji Okino}",
    "26 December 2026",
    "PREPRINT",
    desc,
]:
    assert t in src, t
assert title in ja and "2026年12月26日" in ja and "確定版" in ja
assert src.count(r"\key{Corollary.}") == ja.count("**系．**") == 1
assert src.count(r"\sect{") == 5 and len(re.findall(r"^## [1-5]．", ja, re.M)) == 5
assert re.findall(r"\\key\{Theorem (\d+)\.\}", src) == ["1", "2", "3", "4"]
assert re.findall(r"\*\*定理(\d+)．\*\*", ja) == ["1", "2", "3", "4"]
for t in [
    "0009-0003-9273-9813",
    "SD Lab LLC",
    "10.5281/zenodo.25626511",
    "10,940",
    "964",
    "5299",
    "17174",
    "7,683",
    "62,232",
    "54,548",
    "511",
    "100000322310321",
    "11,652",
    "110002333210110",
]:
    assert all(t in text for text in (src, ja)), t
refs = refs.splitlines()
assert len(refs) == 6
for i, (line, v) in enumerate(zip(refs, [140, 141, 143, 148, 150, 151]), 1):
    assert line in ja
    assert line.startswith(
        f"{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — "
    )
    work, doi = line.split(" DOI ")
    assert re.fullmatch(r"10\.5281/zenodo\.\d{8}", doi)
    assert f"[{i}] " + work.split(". ", 1)[1] + r" \bref{" + doi + "}" in src
    assert f"[{i}," in src or f"[{i}]" in src.split(r"\sect{References")[0]
print("Metadata, abstract, six references, five sections, four theorems and one corollary verified.")
eq = re.findall(r"\\\[\n(.*?)\n\\\]", src, re.S)
assert eq == re.findall(r"\$\$\n(.*?)\n\$\$", ja, re.S)
assert len(eq) == src.count(r"\tag{") == ja.count(r"\tag{") == 33
for i, s in enumerate(eq, 1):
    assert s.endswith(r"\tag{" + str(i) + "}")
print("All 33 numbered displays agree in order and content.")
en_cor = src.split(r"\key{Corollary.}", 1)[1].split(r"\sect{", 1)[0]
ja_cor = ja.split("**系．**", 1)[1].split("## 3．", 1)[0]
assert all("$(u-v)(uv-1)/(uv)$" in t for t in (en_cor, ja_cor))
assert "[6, Theorem 2] excludes $u=v$" in en_cor
assert "Theorem 2 above excludes $uv=1$" in en_cor
assert "[6, 定理2] が $u=v$ を排除" in ja_cor
assert "本稿の定理2が $uv=1$ を排除" in ja_cor
assert all(all(t in doc for t in (r"$a^{11}$", r"$\pm2554416$", "2,590")) for doc in (src,ja))
print("Verified both corollary exclusions in both languages and the numerical details at (16), (19) and (27).")
print("Display digest", sha256("\n\n".join(eq).encode()).hexdigest())
cmd = "python -B code/replay.py --full"
assert src.count(cmd) == 1 and ja.count(cmd) == 1
assert cmd in src.splitlines() and "    " + cmd in ja.splitlines()
assert (
    sha256((root / "data/profiles143.txt").read_bytes()).hexdigest()
    == "a45245ac774eba243d424b990b6ce3081685ce012f90563924be989529d6a2ed"
)
assert len(set((root / "data/profiles143.txt").read_text().splitlines())) == 964
print("Verified 964 inherited profiles and full replay command.")
guide = [(1,1,12,2,6),(2,13,24,7,11),(3,25,30,12,14),(4,31,33,15,16)]
for i, a, b, p, q in guide:
    assert any(
        row.startswith(f"{i}&") and f"&({a})--({b})&{p}--{q}" in row
        for row in src.splitlines()
    )
    assert any(
        row.startswith(f"| {i} |") and f"| ({a})～({b}) | {p}～{q} |" in row
        for row in ja.splitlines()
    )
print("English and Japanese guides agree.")
assert r"32a^3 E_0(w_i)L'(w_i)/P(w_i)" in eq[2]
assert "41,126,249,34,46,189,27,16,16,6,3,2,2,2" in eq[8]
assert "Z_{19}Z_{82}" in eq[10]
assert "82&1&2&1&1" in eq[11]
assert "19085" in eq[19] and "17174" in eq[19] and "5299" in eq[19]
assert r"3+w)=11" in eq[21]
from collections import Counter,defaultdict
profiles=(root/"data/profiles143.txt").read_text().splitlines()
assert [p for p in profiles if all(int(x)%2==0 for x in p)]==['000002222222220']
rows=(root/"data/allocations152.txt").read_text().splitlines()
N,F,C=Counter(),Counter(),Counter()
masks=Counter()
passing=defaultdict(list)
for row in rows:
    word,mask,base,enhanced=row.split()
    m,i,j=map(int,(mask,base,enhanced))
    assert 0<=j<=i<=1 and masks[word]==m
    masks[word]+=1
    k=m.bit_count()
    N[k]+=1
    F[k]+=1-j
    C[k]+=i-j
    if j and k!=9:
        passing[word].append(m)
assert list(masks)==profiles and set(passing)==set(profiles)
assert all(masks[p]==2**sum(int(d)>=2 for d in p) for p in profiles)
assert len(rows)==62232 and sum(F.values())==7683 and sum(C.values())==22
assert sum(map(len,passing.values()))==54548 and len(passing["000002222222220"])==511
for key,tally in [('N',N),('F',F),('C',C)]:
    assert key+'&'+'&'.join(str(tally[k]) for k in range(10)) in eq[28]
special=[p for p in profiles if 0 not in passing[p]]
assert len(special)==5 and all(p+'&' in eq[29] for p in special)
labels=list("12345")+["".join(a) for a in combinations("12345",2)]
for p in special:
    names=[s for s,d in zip(labels,p) if int(d)>=2]
    masks_ok=passing[p]
    ones=[s for j,s in enumerate(names) if 1<<j in masks_ok]
    bits=sum(1<<names.index(s) for s in ones)
    assert ones and all(m & bits for m in masks_ok)
    counts=[m.bit_count() for m in masks_ok]
    target=p+"&1"+r"\text{--}"+str(max(counts))+"&"+",".join(ones)
    assert min(counts)==1
    assert [row.strip().rstrip("\\") for row in eq[29].splitlines()
            if row.strip().startswith(p+"&")]==[target]
print("Verified all five rows of (30) at k=1 and for every surviving allocation.")
print("Allocation records, sign totals and Theorem 1 exclusion verified.")
pens=[s.split() for s in (root/"data/pencils152.txt").read_text().splitlines()]
assert len(pens)==len({s[0] for s in pens})==32 and all(s[0] in masks for s in pens)
for tup,count in Counter(tuple(s[2:]) for s in pens).items():
    assert '&'.join(tup)+'&'+str(count) in eq[31]
assert sum(1 for s in pens if s[-1]=='2')==28
assert ['100000322310321','23','6','3322221','3'] in pens
print("All 32 pencil records match the table. The worked example is present.")
