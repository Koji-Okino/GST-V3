"""Export the 780 inputs in the format of GST v3.26."""
from witness import placement,marks_for,required,analyze,lift
from base import *
import sys
def process(directory=None):
    s=load('results/sharp.json')
    r=load('results/witness.json')
    lookup={(v,p,q):(i,rho) for v,p,q,h,i,rho,x,y,z in s['entries']}
    assert len(lookup)==60
    assert set(lookup)=={(v,p,q) for v,p,q,i,w in r['walks']}
    names={}
    if directory:directory.mkdir()
    for v,p,q,i,w in r['walks']:
        j,rho=lookup[v,p,q]
        assert j==i and len(w)-1==rho+2
        for a in range(14,27):
            obj=placement(v,p,q,required,marks_for(i,a))
            name=f'i{v}_{p:03}_{q:03}_{a}.json'
            K,m=analyze(obj)
            L=K+rho+2*a+(i-2)*(41-a)
            names[name]=(K,L,L+43)
            if directory:(directory/name).write_text(json.dumps(obj,separators=(',',':'))+'\n')
    assert len(names)==780 and sum(v[2] for v in names.values())==r['moves']==446550
    return names
if __name__=='__main__':
    assert len(sys.argv)==2
    print('Exported',len(process(Path(sys.argv[1]))),'inputs')
