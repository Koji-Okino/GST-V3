"""Check metadata, the two sets of displays and the solution table."""
import limit
import json
import re
from pathlib import Path
from pencils154 import WORDS, ROWS, ORDER, DATA

root=DATA.parent
def read(name):
    return (root/name).read_text(encoding="utf-8")

meta,eng,ja,readme=map(read,("ZENODO.md","paper.tex","PROOF_ja.md","README.md"))
head,title,desc,keywords,refs=re.split(r"\n\n## [^\n]+\n\n",meta)
assert head.splitlines()==[
    "Version: v3.154","Publication date: 2026-12-27","Resource type: Preprint",
    "DOI: 10.5281/zenodo.25626556","Creator: Okino, Koji","Affiliation: SD Lab LLC",
    "ORCID: 0009-0003-9273-9813"]
assert re.findall(r"^## (.*)$",meta,re.M)==["Title","Description","Keywords","References"]
assert len(keywords.split(", "))==7 and all(s in eng for s in [title,desc,keywords])
assert all(s in readme for s in [title,desc]) and "2026年12月27日" in ja
assert all("10.5281/zenodo.25626556" in s for s in (eng,ja,readme))
assert "27 December 2026" in eng and "0009-0003-9273-9813" in eng
lines=refs.splitlines()
assert len(lines)==3 and refs.strip() in ja
for j,(line,doi) in enumerate(zip(lines,(25626492,25626511,25626538)),1):
    assert line.startswith(f"{j}. Okino, K. (2026). Generative Structural Theory v3.{150+j} ")
    assert line.endswith(f". SD Lab LLC. DOI 10.5281/zenodo.{doi}")
    assert line[3:].split(" DOI ")[0] in eng and r"\bref{10.5281/zenodo."+str(doi)+"}" in eng
print("Metadata and three direct references verified.")
eq=re.findall(r"\\\[\n(.*?)\n\\\]",eng,re.S)
assert len(eq)==39 and eq==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
assert len(ja.splitlines())==326
for k,s in enumerate(eq,1):
    assert s.endswith(r"\tag{"+str(k)+"}")
assert eng.count(r"\sect{")==6 and len(re.findall("^## ",ja,re.M))==6
assert eng.count(r"\panel{\key{Theorem ")==ja.count("**定理")==3
assert eng.count(r"\panel{\key{Corollary.")==ja.count("**系**")==1
assert "python -B code/replay.py --full" in ja and "python -B code/replay.py --full" in readme
print("Six sections, three theorems, one corollary, 39 identical displays, 326 Japanese source lines.")
table=json.loads(read("data/parameters154.json"))
assert set(table)==set("BCD") and all(set(row)==set("bxyzw") for row in table.values())
for case,word in WORDS.items():
    assert word in eq[2]
    assert "&".join([case,ORDER[case],*ROWS[case]]) in eq[13]
for filename,n in (("profiles143",964),("allocations152",62232),("pencils152",32),("minimum153",29)):
    assert len(read("data/"+filename+".txt").splitlines())==n
assert "54498&43774" in eq[38] and "54490&43766" in eq[38]
print("Four profiles and mark rows, three parameter records and all inherited row counts verified.")
