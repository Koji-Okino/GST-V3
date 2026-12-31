"""Degree 32. Bases of pair directions, off-diagonal tests and degree bounds."""
import limit
from collections import Counter
from csv import DictReader
from itertools import combinations, permutations, product
from pathlib import Path
from math import comb,prod
from functools import lru_cache
root=Path(__file__).resolve().parents[1]
V=tuple(range(1,6))
pairs=tuple(combinations(V,2))
graphs={'I':(12,13,14,15),'III':(12,12,13,13),'IV':(12,12,34,34)}
def label(s):
    return ''.join(map(str,s))
def det(A):
    if not A:
        return 1
    return sum((-1)**j*a*det([r[:j]+r[j+1:] for r in A[1:]])
               for j,a in enumerate(A[0]) if a)
v={s:tuple(int(i in s)-int(5 in s) for i in V[:-1]) for s in pairs}
bases={J for J in combinations(pairs,4) if det([v[s] for s in J])}
def swap(J,h,k):
    return tuple(sorted((set(J)-{h})|{k}))
moves={J:{h:[k for k in pairs if k not in J and swap(J,h,k) in bases]
          for h in J} for J in bases}
def budget(w,z,edge,inf):
    a=sum(int(z[i-1]) for i in edge)
    out=sum(map(int,z))-a
    l=1+int(inf in edge)
    full=(2*a-2*(l==2),8-2*a,out-(l==1),6-out)
    assert min(full)>=0 and sum(full)+l==14
    omit=max(13-2*w,0)
    options=[]
    for drop in product(*(range(min(omit,q)+1) for q in full)):
        if sum(drop)!=omit:
            continue
        h=[q-r for q,r in zip(full,drop)]
        L=w*(w+1)-l*w+comb(l,2)-sum(comb(k,2) for k in h)
        D=tuple(sorted(L-i for k,q in zip(h,full) for i in range(k,q)))
        assert all(0<d<=21 for d in D)
        options.append((L,prod(D),D,tuple(h)))
    L=min(options)[0]
    _,D,h=min(b[1:] for b in options)
    return L,D,h
@lru_cache(None)
def best(name,inf,z):
    E=Counter(divmod(e,10) for e in graphs[name])
    w={s:5+sum(m for t,m in E.items() if set(t)&set(s))//2 for s in pairs}
    assert sum(w.values())==64 and list(w.values()).count(5)<=1
    ell={s:1+int(inf in s) for s in pairs}
    b={s:budget(w[s],z,s,inf) for s in pairs}
    L={s:b[s][0] for s in pairs}
    B={s:L[s]+(min(L[t] for t in pairs if not set(t)&set(s) and w[t]<=6)-1
               if w[s]==7 else 0) for s in pairs}
    costs=[]
    for J in sorted(bases):
        M0=sum(B[s] for s in pairs if s not in J)-9
        picks=[min((M0+B[h]-B[k],k) for k in moves[J][h]) for h in J]
        M=max(M0,*(c for c,k in picks))
        costs.append((M,J,tuple(k for c,k in picks),M0))
    M,J,K,M0=min(costs)
    assert M>=21
    for h,k in zip(J,K):
        assert swap(J,h,k) in bases
    def options():
        for s in pairs:
            if w[s]!=min(w.values()):
                continue
            r=13-2*w[s]
            d0=b[s][1]
            for t in pairs:
                if w[t]!=6 or len(set(t)&set(s))!=1:
                    continue
                d1=b[t][1][0]
                yield prod(d0)*d1*M**(6-r),label(s),label(t),r,d0,d1,M,J,K,M0
    return min(options())
def reverse(z):
    return ''.join(str(2-int(i)) for i in z)

def verify_orbits(data):
    # Reconstruct (3) and the sign test of v3.169 (6) before removing III.
    for g,edges in graphs.items():
        residual=Counter(divmod(e,10) for e in edges)
        def act(t,p):
            return tuple(sorted(p[i-1] for i in t))
        def move(z,p):
            return ''.join(z[i-1] for i in p)
        group=[p for p in permutations(V)
               if Counter(act(t,p) for t in residual.elements())==residual]
        degrees={s:5+sum(q for t,q in residual.items() if set(t)&set(s))//2
                 for s in pairs}
        assert sum(degrees.values())==64
        assert all(6+sum(degrees[t] for t in pairs if len(set(t)&set(s))!=1)
                   +residual[s]==32 for s in pairs)
        def permitted(z):
            return all(2*max(a,4-a)<=degrees[s] for s in pairs
                       for a in [sum(int(z[i-1]) for i in s)])
        signs={''.join(z) for z in product('012',repeat=5) if permitted(z)}
        def orbit(z):
            return {move(v,p) for p in group for v in (z,reverse(z))}
        rows=[d for d in data if d['graph']==g]
        orbits=[orbit(d['source_positive']) for d in rows]
        assert set.union(*orbits)==signs and sum(map(len,orbits))==len(signs)
        assert all(d['positive'] in o and d['positive'].count('1')>=3
                   for d,o in zip(rows,orbits))
        assert (len(signs),len(rows))=={'I':(31,5),'III':(15,6),'IV':(31,6)}[g]
    print('Sign vectors and orbits verified: I 31/5, III 15/6, IV 31/6')

def table():
    data=list(DictReader((root/'data/local171.tsv').read_text('ascii').splitlines(),delimiter='\t'))
    assert len(data)==len({(r['graph'],r['source_positive']) for r in data})==17
    verify_orbits(data)
    flipped=[]
    out=['graph\tsource_positive\tpositive\tframe\ts\tt\tr\td0\td1\tM\tbasis\texchange\tM0\tbound']
    total=Counter()
    maxM=Counter()
    print('Four-element bases',len(bases))
    for row in data:
        g,z=row['graph'],row['positive']
        if g=='III': continue
        fields=tuple(i for i in V if z[i-1]=='1')
        result,frame,z=min((best(g,F[2],y),F,y) for F in permutations(fields,3)
                             for y in (z,reverse(z)))
        bound,s,t,r,d0,d1,M,J,K,M0=result
        if z!=row['positive']:
            assert z==reverse(row['positive'])
            flipped.append((g,row['source_positive']))
        assert r==1 and len(d0)==1
        assert bound<int(row['bound'])
        total[g]+=bound
        maxM[g]=max(maxM[g],M)
        out.append('\t'.join(map(str,(g,row['source_positive'],z,label(frame),s,t,r,','.join(map(str,d0)),d1,M,
                                     ','.join(map(label,J)),','.join(map(label,K)),M0,bound))))
    assert flipped==[('I','01112'),('I','11112'),('I','21111'),
                     ('IV','11112'),('IV','11121')]
    print('Simultaneous sign reversals relative to local171.tsv: I 3, IV 2')
    for g in graphs:
        if g=="III": continue
        print(g,maxM[g],total[g])
    print('Sum',sum(total.values()))
    return '\n'.join(out)+'\n'
if __name__=='__main__':
    assert table().encode('ascii')==(root/'results/rank172.tsv').read_bytes()
