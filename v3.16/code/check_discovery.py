"""Match the initial integer runs to the published input masks and output tables."""
from base import *
from ast import literal_eval
folder=root/'discovery'
data=load('data/counts.json')
stats=dict(data['split_statistics'])
def check(names,keys):
    before=(folder/names[0]).read_text().splitlines()
    after=(folder/names[1]).read_text().splitlines()
    assert len(keys)==len(before)==len(after)
    for k,r,s in zip(keys,before,after):
        j=1000 if k==-1 else k
        token,*raw=map(int,r.split())
        assert token==k and raw==list(map(int,line(j).split()))[1:]
        n=data['ordinary'][str(j)] if j<1000 else data['repair_table'][j-1000][1]
        assert list(map(int,s.split()))==[k,n,*stats[j]]
    print('PASS',len(keys),'initial rows',*names)
check(('plain.in','p.out'),ids)
check(('repair.in','r.out'),[-1])
check(('extra.in','e.out'),range(1000,1027))
lines=(folder/'second.log').read_text().splitlines()
assert len(lines)==140 and lines[-1].startswith('total time ')
for j,raw in zip(P['possible'],lines):
    a,b=raw.split(' ',1)
    values,z=b.rsplit(' ',1)
    coeff=literal_eval(values)
    assert int(a)==j and sum(n for _,n in coeff)==int(z)
    if j==20:
        assert [[p,t,n] for (p,t),n in coeff]==data['exception']
    else:
        assert coeff==[((0,0),data['ordinary'][str(j)])]
print('PASS 139 initial component results, including the exceptional spectrum')
