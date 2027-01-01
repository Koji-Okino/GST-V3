"""Repeat the exploratory list and test searches in a new directory."""
import sys, shutil, subprocess
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from instance import *

def main(dst):
    dst.mkdir(exist_ok=False)
    for f in (here/'history').glob('*.py'):
        code=f.read_text().replace("D.parents[1]/'previous'",repr(str(ROOT/'previous')))
        (dst/f.name).write_text(code)
    for script in ['footprint','run_slots','run_base','block','count']:
        with (dst/(script+'.log')).open('wb') as stream:
            subprocess.run([sys.executable,'-B',script+'.py'],cwd=dst,stdout=stream,
                           stderr=subprocess.STDOUT,check=True)
        print('PASS',script,flush=True)
    for key,entries in LISTS.items():
        file=('slot'+key[1:] if key[0]=='J' else 'B'+key[1:])+'.json'
        recs=json.loads((dst/file).read_text())
        assert len(recs)==len(entries)
        assert {frozenset(v) for v,_,_ in recs}=={V[j] for j in entries}
        assert all(violations(a,CELLS,6)==v==w for v,a,w in recs)
    def box(q):
        return frozenset((k,i) for k,L in groups().items() for i,t in enumerate(L)
                         if all(V[j]&q for j in t))
    v=json.loads((dst/'keep.json').read_text())
    assert {box(set(q)|I) for q in v}=={box(q) for q in TESTS}
    print('PASS 40 lists and 49 maximal failure sets')
if __name__=='__main__':
    main(Path(sys.argv[1]).resolve())
