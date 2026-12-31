"""Rebuild the new inequalities from the plane lists, without transfer.py."""
import limit
from second import ROOT, L, W, deg, forms, LABELS, ORDER, table
from collections import Counter
from itertools import permutations
import json

def extensions(v,e):
    m=dict.fromkeys(LABELS,0)
    m.update(zip(ORDER,map(int,v),strict=True))
    st={x:deg(x)-m[x]-e*(x=='F') for x in LABELS}
    def moved(w):return sum(m[x] for x in w)
    for c in L:
        incident=[r for r in W if all(x in r for x in c)]
        for pi,rho in permutations(incident,2):
            if deg(pi)-moved(pi)<deg(c):continue
            outside=set(LABELS)-set(pi+rho)
            if 'F' in outside and st['F']==2:continue
            k=sum(st[x] for x in outside)
            opts={x:m[x]+e*(x=='F') for x in rho if x not in c and m[x]}
            if deg(rho)<9:opts['res']=9-deg(rho)
            for alpha in opts:
                b=sum(t for x,t in opts.items() if x!=alpha)
                if k<=b:continue
                for nu in incident:
                    if nu==pi:continue
                    row=Counter({pi:k-b, nu:b-k})
                    if alpha=='res':
                        row[rho]+=k
                        for x in rho:
                            if m[x]:row[x]-=k
                    else:row[alpha]+=k
                    yield '.'.join(['transfer',pi,nu,rho,alpha]),row

def main():
    cert=json.loads((ROOT/'data/transfer.json').read_text('ascii'))
    old=table('results/remaining.tsv')[1:]
    new=table('results/transfer.tsv')[1:]
    left=table('results/remaining47.tsv')[1:]
    assert len(old)==len(new)==len(cert)==69
    count=0
    for (ep,v,full,stage,_),(a,b,c,status,n) in zip(old,new,strict=True):
        assert (a,b,c)==(ep,v,full) and stage=='retained'
        h=cert.pop(v)
        assert len(h)==int(n) and all(type(t)==int and t>=0 for t in h.values())
        coords,ineq=forms(v,int(ep))
        extra=dict(extensions(v,int(ep)))
        count+=len(extra)
        ineq.update(extra)
        if status=='excluded':
            total=Counter()
            assert min(h.values())>0
            for j,t in h.items():
                for x,u in ineq[j].items():total[x]+=t*u
            assert total.pop('rhs')<0 and all(t==0 for t in total.values())
        else:
            assert status=='retained' and set(h)==coords
            h['rhs']=1
            assert all(sum(h[x]*u for x,u in r.items())>=0 for r in ineq.values())
    assert not cert and count==155811 and len(left)==47
    assert left==[r for r in new if r[3]=='retained']
    print(count,'additional rows reconstructed by signed minors and sparse sums.')
    print('Verified 22 contradictions and 47 feasible assignments.')
if __name__=='__main__':main()
