"""Check controlled single changes in memory, leaving the distribution untouched."""
from pathlib import Path
from runpy import run_path
import re
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
core=run_path(str(here/'integrity200.py'))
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
assert count==58
print('Equation edits detected in English, Japanese and both together:',count,'each.')


from hashlib import sha256
trial=files.copy()
trial['data/high.tsv']=b'9'+trial['data/high.tsv'][1:]
trial[core["MANIFEST"]]="".join(sha256(trial[k]).hexdigest()+"  "+k+"\n"
    for k in sorted(trial) if k!=core["MANIFEST"]).encode("utf8")
caught(inv,trial)
print("Certificate edit detected after recomputing the manifest.")

values=core["example_values"](files['results/strip200.log'].decode(),
                              files['results/example200.log'].decode())
check=core['check_example']
for doc,lang in ((en,'en'),(jp,'ja')):
    check(doc,values,lang)
    original=','.join(map(str,values))
    assert doc.count(original)==1
    for i in range(len(values)):
        trial=list(values)
        trial[i]+=1
        caught(check,doc.replace(original,','.join(map(str,trial))),values,lang)
    caught(check,doc.replace(original,'1,1,2,2,3,3,3,3,3,3,2,2,1,1'),values,lang)
print('Example edits detected in both sources: 14 each, plus both original defects together.')
