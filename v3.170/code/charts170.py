"""Degree 32. Signs, normalizations and determinant degrees."""
import limit
from itertools import permutations, combinations, product
from collections import Counter
from pathlib import Path

V=range(1,6)
edges=list(combinations(V,2))
graphs={'I':[12,13,14,15],'III':[12,12,13,13],'IV':[12,12,34,34]}

def budget(w,l):
    a,b=divmod(min(2*w+1,14)-l,4)
    return w*(w+1)-l*w+l*(l-1)//2-((4-b)*a*(a-1)+b*a*(a+1))//2

def charts(name,G):
    E=Counter(divmod(p,10) for p in G)
    r={i:sum(v for e,v in E.items() if i in e) for i in V}
    W={s:5+(r[s[0]]+r[s[1]]-E[s])//2 for s in edges}
    assert sum(W.values())==64
    group=[p for p in permutations(V) if sorted(tuple(sorted((p[i-1],p[j-1])))
           for i,j in E.elements())==sorted(E.elements())]
    def orbit(z):
        return (tuple(k[i-1] for i in p) for p in group for k in [z,tuple(2-u for u in z)])
    good=[z for z in product(range(3),repeat=5)
          if all(2*max(z[i-1]+z[j-1],4-z[i-1]-z[j-1])<=w for (i,j),w in W.items())]
    reps=[z for z in good if sum(z)>=5 and z==min(v for v in orbit(z) if sum(v)>=5)]
    def cost(x):
        base={s:budget(w,1+int(x[-1] in s)) for s,w in W.items()}
        B={s:base[s]+(min(base[q] for q in edges if not set(s)&set(q)
           and W[q]<=6)-1 if W[s]==7 else 0) for s in edges}
        def column(s):
            return sum(2-int(i in x) for i in V if i not in s)+sum(
                B[k] for k in edges if len(set(k)&set(s))!=1)
        return sum((1+E[s])*column(s) for s in edges)
    assert [len(good),len(reps)]=={'I':[31,5],'III':[15,6],'IV':[31,6]}[name]
    print(name,len(good),'sign vectors,',len(reps),'orbits')
    for z in reps:
        mixed=[j for j in V if z[j-1]==1]
        assert len(mixed)>=3
        value,frame=min((cost(x),x) for x in permutations(mixed,3))
        yield (name,''.join(map(str,z)),*frame,value)

def table():
    assert [[budget(w,r) for r in (1,2)] for w in [5,6,7]]==[[17,15],[24,21],[34,31]]
    out=[row for k,g in graphs.items() for row in charts(k,g)]
    print('Bounds per graph',[max(z[-1] for z in out if z[0]==k) for k in graphs])
    print('Sum of seventh powers',sum(row[-1]**7 for row in out))
    return "graph\tpositive\tzero\tone\tinfinity\tdegree_bound\n"+''.join(
        '\t'.join(map(str,row))+'\n' for row in out)

if __name__=='__main__':
    ref=Path(__file__).resolve().parents[1]/'results'/'charts170.tsv'
    assert table().encode('ascii')==ref.read_bytes()
