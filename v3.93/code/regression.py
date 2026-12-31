"""Adversarial changes to in-memory records and disposable copies of tables."""
import copy, json, shutil, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from rebuild import ROOT
import vieta, second, five, path, triangle16
if not __debug__: raise RuntimeError('Enable assertions')
rows=list(map(str.split,(ROOT/'data/survivors.txt').read_text().splitlines()))
ref=next(t for t in map(json.loads,(ROOT/'data/vieta.jsonl').read_text().splitlines()) if t[0]==987)
assert vieta.verify_all(rows,[ref])==second.all_sums(rows,[ref])=={987:987,988:987}
count=0
def passed(name):
    global count
    count+=1
    print('%02d detected'%count,name)
def dual(name,changes):
    x=[copy.deepcopy(ref)]
    changes(x)
    for check in (vieta.verify_all,second.all_sums):
        try: check(rows,x)
        except (AssertionError,ValueError): continue
        raise AssertionError((name,check))
    passed(name)
dual('wrong row',lambda x:x[0].__setitem__(0,988))
dual('wrong input word',lambda x:x[0].__setitem__(2,'ABNhLcKgLNf'))
dual('missing reversal',lambda x:x[0][3].pop())
dual('duplicate coverage',lambda x:x.append(copy.deepcopy(ref)))
dual('pole outside the word',lambda x:x[0].__setitem__(4,11))
dual('gap at infinity',lambda x:x[0][5][0].__setitem__(1,6))
dual('gap outside the word',lambda x:x[0][5][0].__setitem__(1,18))
dual('zero multiplier',lambda x:x[0][5][0].__setitem__(0,0))
dual('negative multiplier',lambda x:x[0][5][-1].__setitem__(0,-2))
dual('incorrect positive multiplier',lambda x:x[0][5][0].__setitem__(0,3))
dual('missing inequality',lambda x:x[0][5].pop())
dual('bad side',lambda x:x[0][5][-1][1].__setitem__(1,0))
dual('wrong bound',lambda x:x[0][5][-1][1].__setitem__(1,-1))
dual('invisible pole',lambda x:x[0][5][-1][1].__setitem__(0,[1,0,-1,0,0]))
dual('nonzero coefficient sum',lambda x:x[0][5][-1][1][0].__setitem__(0,5))
dual('no strict term',lambda x:x[0].__setitem__(5,x[0][5][6:8]+[[2,[[0,0,0,1,-1],-1]],[1,[[0,0,1,-1,0],1]]]))
assert five.same_sheet('bQbTTc') and not five.same_sheet('bbTQTc')
passed('parity change between targets')
assert path.obstruction('GBFC')==3
assert path.obstruction('GOMLBFALMOC') is None
passed('odd M count in case 3')
def reject(name,fn):
    try: fn()
    except AssertionError: passed(name);return
    raise AssertionError(name)
reject('one missing triangle word',lambda:triangle16.check([w for p,w in rows if p==triangle16.PROFILE][:-1]))
reject('one missing path word',lambda:path.check([w for p,w in rows if p==path.PROFILE][:-1]))
with TemporaryDirectory() as d:
    dest=Path(d)
    for name in ('code','data','results'):
        shutil.copytree(ROOT/name,dest/name)
    def run():
        return subprocess.run([sys.executable,'-B','code/run.py'],cwd=dest,capture_output=True)
    assert run().returncode==0
    for name in ['data/survivors.txt','data/candidates.txt']+['results/'+s+'.txt' for s in
                  ['index','flow','certificates','excluded','survivors','candidates','five','path']]:
        f=dest/name
        original=f.read_bytes()
        f.write_bytes(original[:-1])
        p=run()
        assert p.returncode and b'AssertionError' in p.stderr
        f.write_bytes(original)
        passed('byte change in '+name)
    assert run().returncode==0
assert count==30
print('All 30 changes detected. Unmodified controls passed.')
