"""Cross-check the two texts, provenance, residual table and metadata."""
import limit
import hashlib, json, re, sys, zipfile
from collections import Counter
from itertools import permutations
from pathlib import Path
from check125 import root, orders, contrasts
from mirror import reflection
from ratio123 import blocks, quadratic


def read(name):
    return (root / name).read_text(encoding="utf-8")


en, ja, meta = map(read, ("paper.tex", "PROOF_ja.md", "ZENODO.md"))
displays = re.findall(r"\\\[\n(.*?)\n\\\]", en, re.S)
assert len(displays) == 25 and displays == re.findall(r"^\$\$\n(.*?)\n\$\$$", ja, re.S | re.M)
assert all(d.endswith(r"\tag{" + str(i) + "}") for i,d in enumerate(displays, 1))
assert en.count(r"\sect{") == len(re.findall(r"^## [1-6]　", ja, re.M)) == 6
assert re.findall(r"\\key\{(Theorem [0-9]|Lemma [0-9]|Corollary)\.\}", en) == [
    "Theorem 1", "Lemma 1", "Theorem 2", "Theorem 3"]
assert re.findall(r"\*\*(定理[0-9]|補題[0-9]|系)\*\*", ja) == [
    "定理1", "補題1", "定理2", "定理3"]
assert "PREPRINT" in en and "確定版" in ja
assert "DRAFT" not in en and "初稿" not in ja
identities = re.findall(r"\\begin\{equation\*\}\n(.*?)\n\\end\{equation\*\}", en)
assert len(identities) == 2 and identities == re.findall(r"^\$([^$\n]+)\$$", ja, re.M)
assert "other five quadratic splits each have a nonreal conjugate pair" in en
assert "他の五つの二次因子はいずれも非実共役対を持つ" in ja
assert len(contrasts) == 165
linear = {frozenset(blocks[c]) for c in blocks if c not in quadratic}
labelings = []
for t in permutations("12345"):
    perm = dict(zip("12345", t))
    if {frozenset(perm[i] for i in block) for block in linear} == linear:
        labelings.append("".join(t))
assert labelings == ["12345", "21435"]
assert Counter(len(w) for r,w,d in orders) == {7:35, 9:3}
for i in (35,36,37):
    r,w,d = orders[i]
    assert len(w)==9 and str(i)+"&"+str(r)+r"&\mathtt{"+w+"}&"+d in displays[1]
left = json.loads(read("data/remaining125.json"))
assert len(left) == 7 and Counter(d for r,w,d in left)==dict(IN=2, LO=2, LN=1, IO=1, NO=1)
for table, fixed, total in [(orders[:35], [4,21,30], 19), (left, [30], 4)]:
    mapping = {}
    for row in table:
        r,w,d = row
        mirror = [2,*reflection(w,d)]
        assert r==2 and len(w)==7 and mirror in table
        i,j = orders.index(row),orders.index(mirror)
        mapping[i]=j
        if table is left:
            assert set(d)<=set('ILNO') and set(d)&set('NO')
            assert Counter(w.upper()) == Counter('ABGKM'+d)
            missing = set(quadratic)-set(w.upper())
            assert len(missing)==5 and set('FHJ')<=missing
            assert str(i)+r" & \texttt{"+w+"} & "+d+" & "+str(j)+r"\\" in en
            assert "|"+str(i)+"|"+chr(96)+w+chr(96)+"|"+d+"|"+str(j)+"|" in ja
    assert all(mapping[j]==i for i,j in mapping.items())
    assert [i for i,j in mapping.items() if i==j]==fixed
    assert sum(i<=j for i,j in mapping.items())==total
assert r"3\,221&8\,420&22\,723&66\,626&101\,008" in displays[7]
assert "38-18-13=7" in displays[7]
assert meta.split("\n\n",1)[0].splitlines()==[
    "Version: v3.125", "Publication date: 2026-12-23", "Resource type: Preprint",
    "DOI: 10.5281/zenodo.25530358", "Creator: Okino, Koji",
    "Affiliation: SD Lab LLC", "ORCID: 0009-0003-9273-9813"]
assert re.findall(r"^## (.*)$",meta,re.M)==["Title","Description","Keywords","References"]
assert "pdftitle={"+meta.split("## Title\n\n")[1].split("\n\n")[0]+"}" in en
assert "pdfkeywords={"+meta.split("## Keywords\n\n")[1].split("\n\n")[0]+"}" in en
assert meta.split("## Description\n\n")[1].split("\n\n## Keywords")[0] == en.split(
    r"\subhead{Abstract}")[1].split(r"\subhead{Two kinds of equality}")[0].strip()
refs=meta.split("## References\n\n")[1].strip().splitlines()
assert len(refs)==3
for i,line in enumerate(refs,1):
    assert line.startswith(str(i)+". ") and line in ja
    body,doi=line[3:].split("DOI ")
    assert "["+str(i)+"] "+body.replace("—","---")+r"\bref{"+doi+"}" in en
print("Matched 25 displays, six sections, three theorems, one lemma and three references.")
print("Verified input digest, 165 contrasts, 38 orders, 7 survivors, 4 orbits and metadata.")
print("Matched two further identities, the five absent splits per order and both profile symmetries.")
if len(sys.argv)==2:
    previous=Path(sys.argv[1])
    assert hashlib.sha256(previous.read_bytes()).hexdigest()=="fdec636ea2efd10f8027b6f8a7e0efb5c86e698db7a830a829f43476e62aa2e3"
    paths=["code/"+n+".py" for n in ["cuts","limit","shared123","ratio123","new","mirror","cubics122","manifest"]]
    paths+=["data/remaining123.json","data/remaining124.json"]
    with zipfile.ZipFile(previous) as z:
        for path in paths:
            assert z.read(path)==(root/path).read_bytes(),path
    print("Verified the v3.124 ZIP digest and ten inherited files byte for byte.")
else:
    assert len(sys.argv)==1
