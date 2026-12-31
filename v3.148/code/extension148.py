"""Additional check of projection148's residual factors over Q[k]/(f).
Reuse the assignments and integer matrices. Use no finite-field rank decisions.
"""
import limit
from collections import Counter
from flint import fmpq_poly as Rat
from projection148 import (choices,assignments,constraints,minors,content,exact,
                           gradient,strip,discriminant)


def kernel(matrix,f):
    rows=[[Rat(x)%f for x in r] for r in matrix]
    n=len(rows[0])
    solution=[Rat([]) for _ in range(n)]
    pivots=[]
    free=[]
    for j in range(n):
        i=next((i for i,r in enumerate(rows) if r[j]),None)
        if i is None:
            free.append(j)
            continue
        pivot=rows.pop(i)
        g,b,_=pivot[j].xgcd(f)
        assert g==1
        pivot=[(z*b)%f for z in pivot]
        assert pivot[j]==1
        pivots.append((j,pivot))
        for r in rows:
            if r[j]:
                c=r[j]
                for l in range(j,n):
                    r[l]-=(c*pivot[l])%f
    if not free:
        return None
    assert len(free)==1
    solution[free[0]]=Rat([1])
    for j,r in reversed(pivots):
        solution[j]=(-sum(z*u for z,u in zip(r,solution,strict=True)))%f
    assert all(not (sum(Rat(z)*u for z,u in zip(r,solution,strict=True))%f) for r in matrix)
    return solution


def outcome(rows,f):
    if f.degree()==2 and f[1]**2<4*f[0]*f[2]:
        return 'nonreal'
    f=Rat(f)
    v=kernel(rows,f)
    if v is None:
        return 'full'
    # Form the two partial derivatives directly.
    D=[Rat([]) for _ in range(11)]
    for i in range(6):
        for j in range(6):
            D[i+j]+=v[10+i]*v[10+j]
    for i in range(2):
        for j in range(10):
            D[i+j]-=4*v[16+i]*v[j]
    G=[[Rat([]) for j in range(12)] for i in range(15)]
    for i in range(10):
        for j in range(6):
            G[i+j][j]=(i+1)*D[i+1]
            G[i+j][6+j]=(10-i)*D[i]
    assert kernel(G,f) is None
    return 'gradient'


def main():
    cache={}
    ct=Counter()
    for w,c,m,h,p,status in choices():
        if len(c)!=1 or len(m)!=7 or sum(m.values())!=10:
            continue
        for labels in assignments(m,h,p):
            if labels not in cache:
                rows=[r for j,H in zip((0,1,2,3,-1,4,5,6,7),labels,strict=True)
                      for r in constraints(j,H)]
                g,v=minors(rows)
                if v is not None:
                    if not any(v[16:]):
                        cache[labels]=()
                        continue
                    D=discriminant(v)
                    d=content(D)
                    assert strip(d).degree()==0
                    g,_=minors(gradient([exact(x,d) for x in D]))
                cache[labels]=tuple(outcome(rows,f) for f,e in g.factor()[1])
            ct.update(cache[labels])
    assert sum(ct.values())==272
    print('Over Q[k]/(f), after dropping negative-discriminant quadratics:',sorted(ct.items()))
    print('Verified all 272 residual factor occurrences.')


if __name__=='__main__':
    main()
