"""Check controlled single changes in memory, leaving the distribution untouched."""
from pathlib import Path
from runpy import run_path
import re
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
core=run_path(str(here/'integrity194.py'))
inv,eqs=core['inventory'],core['equations']
base=here.parent
files={p.relative_to(base).as_posix():p.read_bytes() for p in base.rglob('*') if p.is_file()}
def caught(fn,*args):
    try:
        fn(*args)
    except AssertionError:
        return
    raise RuntimeError('unexpected acceptance')
inv(files)
for name in sorted(files):
    trial=files.copy()
    trial[name]+=b'x'
    caught(inv,trial)
    del trial[name]
    caught(inv,trial)
caught(inv,{**files,'__extra__':b''})
print('Single-file changes and deletions detected:',len(files),'each. Added file detected.')
en,jp=[files[k].decode('utf8') for k in ('paper.tex','PROOF_ja.md')]
eqs(en,jp)
def mutants(doc,pattern):
    for m in re.finditer(pattern,doc,re.S):
        i=m.start(1)
        yield doc[:i]+'1+'+doc[i:]
count=0
for x,y in zip(mutants(en,core['EN']),mutants(jp,core['JA']),strict=True):
    caught(eqs,x,jp)
    caught(eqs,en,y)
    caught(eqs,x,y)
    count+=1
assert count==76
print('Equation edits detected in English, Japanese and both together:',count,'each.')

right = "$(L_h-L_i)E-z(L_h+L_i)O$"
wrong = right.replace("E-z","E+z")
caught(eqs,en.replace(right,wrong),jp)
caught(eqs,en,jp.replace(right,wrong))
caught(eqs,en.replace(right,wrong),jp.replace(right,wrong))
print("Wrong sign before (66) detected in English, Japanese and both together.")

# Change a heading, then regenerate the manifest. This isolates schema
# validation from digest verification.
from hashlib import sha256
for name in core["HEADERS"]:
    trial=files.copy()
    trial[name]=b"renamed_"+trial[name]
    trial[core["MANIFEST"]]="".join(sha256(trial[k]).hexdigest()+"  "+k+"\n"
        for k in sorted(trial) if k!=core["MANIFEST"]).encode("utf8")
    caught(inv,trial)
print("Renamed TSV headers detected after recomputing the manifest:",len(core["HEADERS"]))
