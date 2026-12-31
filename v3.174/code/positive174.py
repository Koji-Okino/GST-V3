"""Symbolic identities for the real quartic and a direct table recheck."""
import limit
import csv
from collections import Counter
from itertools import combinations
from pathlib import Path
import sympy as s

def quartic(x):
    y=[v-sum(x)/5 for v in x]
    return s.expand(30*sum(v**4 for v in y)-7*sum(v**2 for v in y)**2)

def quadric(x,ij):
    return s.expand(sum((x[i]-x[j])**2*(-2 if i not in ij and j not in ij else 1)
                        for i,j in combinations(range(5),2))/6)
a,b,c,t,z=s.symbols('a b c t z')
v=(3,3,-2,-2,-2)
u=(a,-a,b,c,-b-c)
f=quartic([z*i+t*j for i,j in zip(v,u)])
assert f.coeff(t,0)==f.coeff(t,1)==0
assert s.expand(2*f.coeff(t,2)-z**2*(4800*a**2+600*(b**2+c**2+(b+c)**2)))==0
x=(z,t*a,t*b,t*c,-t*(a+b+c))
f=quartic(x)
assert f.coeff(t,0)==8*z**4 and f.coeff(t,1)==0
edges=list(combinations(range(5),2))
for ij in edges:
    q=quadric(x,ij)
    if 0 in ij:
        assert s.expand(18*q*q-f).coeff(t,0)==s.expand(18*q*q-f).coeff(t,1)==0
    else:
        assert s.expand(72*q*q-f).coeff(t,0)==0
    for kl in edges:
        assert quadric([s.Integer(i in kl) for i in range(5)],ij)==int(ij==kl)
print('Quartic transverse Hessian, both singleton expansions and 100 indicator values verified.')
base=Path(__file__).resolve().parents[1]
with open(base/'results/profiles174.tsv',encoding='ascii') as source:
    rows=list(csv.DictReader(source,delimiter='\t'))
counts=Counter()
for row in rows:
    g,n,A=map(int,[row['g'],row['n'],row['A']])
    t=list(map(int,row['profile']))
    assert sum(t[:5])==A and 7*n-3*sum(t)==g
    bad=[]
    for (i,j),w in zip(edges,t[5:]):
        left=2*n-sum(t[5:])+w
        ins=t[i]+t[j]
        out=[t[h] for h in range(5) if h!=i and h!=j]
        wit=str(i+1)+str(j+1)
        if (ins>left or sum(out)>2*left) and not (w==0 and left%2==0 and ins*sum(out)==0):
            bad.append((1,wit))
        if ins==left and w%2:
            if any(k%2 for k in out):
                bad.append((2,wit))
            if ins%2:
                bad.append((3,wit))
    stage,wit=min(bad,default=(4,'-'))
    assert (['degree','outside','odd','pass'][stage-1],wit)==(row['stage'],row['pair'])
    counts[g,n,stage]+=1
for g,n in sorted({k[:2] for k in counts}):
    print(g,n,*(sum(counts[g,n,i] for i in range(j,5)) for j in range(1,5)))
assert len(rows)==len(set((r['g'],r['n'],r['profile']) for r in rows))==975
assert sum(v for (g,n,i),v in counts.items() if i==4)==668
