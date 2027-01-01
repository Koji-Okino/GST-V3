"""Shared GST input and output conventions. Run with assertions enabled."""
import json,sys,resource,hashlib,subprocess
from pathlib import Path
from itertools import product
from math import prod
from functools import cache
from collections import Counter
if not __debug__:raise RuntimeError('Enable assertions')
limit=27_500_000_000
resource.setrlimit(resource.RLIMIT_AS,(limit,limit))
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root/'previous'))
import profiles as old
def load(path):
    return json.loads((root/path).read_bytes())
def emit(path,obj):
    b=(json.dumps(obj,indent=2,sort_keys=True)+'\n').encode()
    if '--write' in sys.argv:(root/path).write_bytes(b)
    assert (root/path).read_bytes()==b,path
    print('PASS',path,flush=True)
def bits(t):return sum(1<<j for j in t)
def indexes(m):
    while m:
        b=m&-m
        yield b.bit_length()-1
        m-=b
P=load('previous/data/profiles.json')
E=load('previous/data/reuse.json')
Q=set(E['required_union'])
ids=[i for i in P['possible'] if i!=20]
V=old.V
cells=old.CELLS
X=(1<<45)-1
pairs=[(5,63),(27,72),(28,73)]
patterns=list(product(range(3),repeat=3))
assert len(ids)==138 and len(Q)==44 and 139 in Q
assert V[20]=={139} and all(139 not in V[j] for j in ids)
assert all((len(cells[p]),len(cells[q]))==(2,4) for p,q in pairs)
def required(i):
    if i<1000:return set(range(140))-V[i]
    return Q|{pair[k-1] for pair,k in zip(pairs,patterns[i-1000]) if k}
def line(i):
    req=required(i)
    return ' '.join(map(str,[i,len(req)]+[bits(cells[j]) for j in sorted(req)]))+'\n'
def raw_counts(exe,keys):
    r=subprocess.run([str(Path(exe).resolve())],input=''.join(map(line,keys)),capture_output=True,text=True,check=True)
    rows=[list(map(int,t.split())) for t in r.stdout.splitlines()]
    assert [t[0] for t in rows]==list(keys)
    return rows
