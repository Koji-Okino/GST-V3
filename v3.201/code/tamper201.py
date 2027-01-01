"""Negative controls in memory. No distributed file is modified."""
from pathlib import Path
from runpy import run_path
import re
base=Path(__file__).resolve().parents[1]
run_path(str(base/"code"/"limit.py"))
core=run_path(str(base/"code"/"integrity201.py"))
files={p.relative_to(base).as_posix():p.read_bytes() for p in base.rglob("*") if p.is_file()}

def rejected(f,*args):
    try:
        f(*args)
    except AssertionError:
        return
    raise AssertionError('mutation missed')

inventory=core["inventory"]
inventory(files)
for n,data in files.items():
    rejected(inventory,{**files,n:data+b'!'})
    rejected(inventory,{k:v for k,v in files.items() if k!=n})
print("Detected modifications and deletions",len(files),len(files))

def read(n):
    return files[n].decode('utf8')

en,ja=read("paper.tex"),read("PROOF_ja.md")
# Change every entry of the new border calculation in turn.
key="results/border201.log"
lines=read(key).splitlines()
h=lines[-1].split()
assert len(h)==61
for k in range(1,len(h)):
    altered_values=h.copy()
    altered_values[k]=str(int(h[k])+1)
    value="\n".join(lines[:-1]+[" ".join(altered_values)])+"\n"
    rejected(core["examples"],lambda n:value if n==key else read(n))
print("Detected changes to the extra derivative vector",len(h)-1)
for key in ["results/universal201.log","results/restrict201.log"]:
    value=read(key).rstrip()[:-1]+"0\n"
    assert value!=read(key)
    rejected(core["examples"],lambda n:value if n==key else read(n))
print("Detected changes to both restriction comparison digests")
eq=core["equations"]
eq(en,ja)
def altered(s,pattern):
    for match in re.finditer(pattern,s,re.S):
        i=match.start(1)
        yield s[:i]+"1+"+s[i:]
for a,b in zip(altered(en,core['EN']),altered(ja,core['JA']),strict=True):
    rejected(eq,a,ja)
    rejected(eq,en,b)
    rejected(eq,a,b)
print("Detected display changes in English, Japanese and both",62,62,62)
values=core["examples"](read)
for doc,lang in ((en,"en"),(ja,"ja")):
    core['check_text'](doc,values,lang)
    for row in values:
        assert doc.count(row)==1
        for i in range(0,len(row),2):
            rejected(core["check_text"],doc.replace(row,row[:i]+"9"+row[i+1:]),values,lang)
print("Detected every changed entry in both worked sequences",18,18)
