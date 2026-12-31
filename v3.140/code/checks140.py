"""Controls for the certificate reader and arithmetic checks on endpoint counts."""
import limit
import contextlib
from copy import deepcopy
import io
import json
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory

from cert140 import ROOT, verify
from corners140 import CASES

data = json.loads((ROOT/'data'/'quartic140.json').read_text('ascii'))
assert sum(val>0 for val in data['w']) == 4967
def trials():
    # Keep the true certificate unchanged. A positive multiple still proves (18).
    def double(x):
        return 2*x if type(x) is int else list(map(double,x))
    yield 'positive scaling', {k:double(v) for k,v in data.items()}, True
    for name,path,change in [
        ('weight sign',('w',0),lambda u:-1),
        ('coefficient type',('c',0),float),
        ('list length',('w',),lambda u:u[:-1]),
        ('equality coefficient',('c',0),lambda u:u+1),
        ('asymmetry',('G',0,1),lambda u:u-1),
        ('positive definiteness',('H',0,0,0),lambda u:0),
        ('shifted minor',('G',0,0),lambda u:10**8),
        ('one quartic coefficient',('G',0,0),lambda u:u+1)
    ]:
        d=deepcopy(data)
        parent=d
        for t in path[:-1]:
            parent=parent[t]
        parent[path[-1]]=change(parent[path[-1]])
        yield name,d,False

with TemporaryDirectory() as out:
    p=Path(out)/'input.json'
    for name,d,ok in trials():
        p.write_text(json.dumps(d), encoding='ascii')
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                verify(p)
            accepted=True
        except AssertionError:
            accepted=False
        assert accepted == ok, name
        print('Accepted' if ok else 'Rejected',name)

loss,jets={},{}
for (a,b),(_,_,_,m) in CASES.items():
    n=CASES[b,a][3]-int(a==b)
    N=m+n-1
    dim=comb(N+1,2)-comb(N-m+1,2)-comb(N-n+1,2)
    assert dim==m*n
    loss[b]=loss.get(b,0)+dim
    jets[b]=jets.get(b,0)+N
assert [jets[b] for b in (0,1,-1,None)]==[135,146,96,319]
assert [loss[b] for b in (0,1,-1,None)]==[3933,3916,2352,8321]
res_degree=322**2+326**2
assert res_degree==209960 and res_degree-648==209312
target=res_degree-648-sum(loss.values())
assert target==190790
assert 322*325+326*325==209312+4*322
print('Projection degree',target,'from local losses',sum(loss.values()))
for j,n,m in [(8,26,2980),(9,23,2354),(10,21,1906)]:
    assert 212//j==n and 2*(target//(2*j*j))==m
    print('At least',j,'directions, fixed endpoint',n,'ordered pairs',m)
