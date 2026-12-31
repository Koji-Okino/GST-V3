"""Force u_ML > 0 in the last reflection class, then test every final column."""
import limit
import sys
from pathlib import Path
from collections import Counter
from hashlib import sha256
from local import LINEAR, marks, rays, extend, prune, data
from pair_balance import prune_pairs
from pair_alt import replay

def main(folder):
    word='011222112'
    ys,cs,q=marks(1,word)
    cs+=('A1',)
    assert ''.join(ys)=='BFHIJLNO' and cs==('G1','K1','L1','M1','N1','A1')
    def u(v,c,y):return v[4+8*cs.index(c+'1')+ys.index(y)]
    def flag(v):return u(v,'M','L')>0
    V=rays(ys,cs,q)
    ps=[];counts=[]
    rounds=[]
    expected=[(314,229),(215,197),(122,38),(45,),(39,21),(33,),(45,45)]
    for t in '0462531':
        if t!='0':
            T=LINEAR[int(t)-1]
            V=extend(V,ys,cs,q,T,len(ps))
            ps.append(T)
        n=len(V)
        V=prune(1,ys,cs,q,V,ps,lambda *args:None)
        ordinary=len(V)
        V=[v for v in V if all(not u(v,c,'L') for c in 'GKLNA')]
        lim=dict(zip(ys,q)) | dict.fromkeys(ps,1)
        stats=Counter()
        deleted=[]
        while True:
            # Compare the full round, including the contact filter.
            start=len(V)
            before=sum(stats.values())
            rows=data(ys,cs,sorted(V),ps)
            forced=[s for v,_,_,s in rows if flag(v)]
            V=[v for v,_,_,s in rows if any(
                all(len(s[x]|h[x])<=lim[x] for x in s) for h in forced)]
            assert V
            h1,h2=sha256(),sha256()
            def event(i,j,k):
                h1.update(f'{i},{j},{k}\n'.encode('ascii'))
                stats[k]+=1
            tests=Counter()
            # Both implementations construct a fresh graph on the filtered list.
            U=prune_pairs(1,ys,cs,q,V,ps,event)
            assert U==replay(V,ys,cs,q,1,tuple(ps),tests,h2)
            assert h1.digest()==h2.digest()
            deleted.append(sum(stats.values())-before)
            V=U
            if start==len(V):break
        rounds.append(tuple(deleted))
        counts.append((n,ordinary,len(V)))
        print(t,n,ordinary,len(V),'positive',sum(map(flag,V)),'edges deleted',sum(stats.values()))
    assert rounds==expected
    assert counts==[(129,92,60),(66,61,56),(67,60,27),(26,26,26),(31,30,20),(28,28,28),(28,28,27)]
    assert len(V)==27 and any(map(flag,V))
    for v in V:
        b,f,h,i,j,l,n,o=[u(v,'M',x) for x in ys]
        assert h+i==b+f and j+l==f
        assert all(u(v,c,x)==0 for c in 'GK' for x in ys)
    names=['E1-E'+str(j) for j in range(2,6)]+[c+'.'+y for c in cs for y in ys]+['E1-'+p for p in ps]
    table=['\t'.join(map(str,row)) for row in [names,*sorted(V)]]
    (folder/'last27.tsv').write_bytes(('\n'.join(table)+'\n').encode('ascii'))
    print('All 27 columns satisfy the two equalities and all endpoint zeros.')

if __name__=='__main__':main(Path(sys.argv[1]))
