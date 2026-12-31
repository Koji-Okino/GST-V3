"""Rebuild the tuples. Check all split factors and every real embedding."""
import limit
import sympy as s
from itertools import combinations
from math import prod
import json
from pencils154 import a,DATA,WORDS,ORDER,ROWS,LABELS,inverse
from eliminate154 import polynomial,gcd

def params(case):
    if case=='A':
        return s.QQ,tuple(s.QQ(i,3) for i in (-10,-1,-1,-4,0,0))
    K=s.QQ.algebraic_field(s.CRootOf(polynomial(case),0))
    tab=json.loads((DATA/'parameters154.json').read_text('ascii'))[case]
    return K,(K.unit,)+tuple(K.new([s.QQ.convert(s.Rational(c)) for c in tab[k]]) for k in 'bxyzw')

def reconstruct(case):
    E,(a,b,x,y,z,w)=params(case)
    A,t=s.ring('t',E)
    c=-2 if case=='D' else 1
    assert a+2*b
    (X,Y,Z),(P,Q,I,R,L,N)=inverse(c*t+1,t,-2*t+a,t+b)
    H=X+Y+Z
    assert H==3*P*Q
    i,r,l=I.monic(),R.monic(),L.monic()
    if case=='A':
        assert i==(t-x)*(t-y)
        K=(t-x)*l
        T=(t-y)*r
        rows=[(t-x,t-y),(None,r),(l,None)]
    else:
        r1,l1=r.exquo(t-y),l.exquo(t-z)
        rows=[(None,i) if case=='B' else (t-x,i.exquo(t-x)),(t-y,r1),(t-z,l1)]
        K=(t-(w if case=='B' else x))*(t-y)*(t-z)
        T=rows[0][1]*r1
        if case!='B': T=T*((t+w) if case=='C' else w)
        assert not (T-K)%l1
    assert not (T-2*K)%N
    J=K+T
    fs=dict(zip(ORDER[case],[J*X,J*Y,A.zero,H*K,H*K-J*Z]))
    fs=[fs[k] for k in "12345"]
    p,q,ii,rr,ll,n,g=ROWS[case]
    labels={p:P,q:Q,n:N,g:None,''.join(sorted(ORDER[case][-2:])):J}
    for lab,polys in zip([ii,rr,ll],rows):
        for k,h in zip(lab.split('/'),polys):
            if k!='-':labels[k]=h
    return fs,labels

def verify(case):
    fs,labels=reconstruct(case)
    assert max(p.degree() for p in fs)==9 and gcd(fs).degree()==0
    terms=[(p-q)*(q-r)*(r-p) for p,q,r in combinations(fs,3)]
    assert len(terms)==10 and all(terms) and max(p.degree() for p in terms)==26
    D=gcd(terms).monic()
    assert D.degree()==17 and D.is_squarefree
    assert D==prod(p for p in labels.values() if p is not None).monic()
    for lab,p in labels.items():
        for i,j in combinations(range(5),2):
            same=(str(i+1) in lab)==(str(j+1) in lab)
            dif=fs[i]-fs[j]
            if p is None:
                assert (dif.degree()<9)==same
            else:
                assert not dif.rem(p) if same else dif.gcd(p).degree()==0
    sizes=[0 if k not in labels else 1 if labels[k] is None else labels[k].degree() for k in LABELS]
    assert ''.join(map(str,sizes))==WORDS[case]
    active=[k for k,n in zip(LABELS,sizes) if n>=2]
    discs=[labels[k].discriminant() for k in active]
    print(case,"gcd one, ten products, squarefree degree 17+1, infinity",ROWS[case][-1],"discriminants",active)
    if case=='A':
        assert all(discs)
        sigs=[''.join('+' if d>0 else '-' for d in discs)]
    else:
        m=s.Poly(polynomial(case),a)
        intervals=m.intervals(eps=s.Rational(1,10**35))
        points={'B':[-2707,207,6276],'C':[-21660,-1897,366],'D':[952,1052]}[case]
        assert len(intervals)==m.count_roots(-s.oo,s.oo)==len(points)
        sigs=[]
        for (lo,hi),mult in intervals:
            assert mult==1
            left=s.floor(lo*1000)
            assert left==points[len(sigs)]
            assert s.floor(hi*1000)==left and m.count_roots(s.Rational(left,1000),s.Rational(left+1,1000))==1
            assert m.count_roots(lo,hi)==1
            sig=''
            for d in discs:
                p=s.Poly.from_list(d.to_list(),a,domain=s.QQ)
                assert p.eval(lo)*p.eval(hi)>0 and not p.count_roots(lo,hi)
                sig+='+' if p.eval(lo)>0 else '-'
            print(case,'interval left * 1000',left,'signs',sig)
            sigs.append(sig)
    masks=[sum((j=='-')<<i for i,j in enumerate(seq)) for seq in sigs]
    print(case,sigs,"masks",masks,"real multiplicities",[18-2*m.bit_count() for m in masks])
    assert masks=={'A':[32],'B':[8,16,0],'C':[4,3,8],'D':[6,6]}[case]
    if case=='D':
        K,(u,b,*_)=params(case)
        v=(K.one+2*b)/(u+2*b)
        def ev(g):
            return sum((K.convert(j)*v**i for (i,),j in s.Poly(g,a).terms()),K.zero)
        assert v!=u and not ev(polynomial(case))
        assert ev(s.Poly.from_list(b.to_list(),a,domain=s.QQ).as_expr())==-b/(u+2*b)
        trace=10645344*a**3-49894920*a**2+78219465*a-42058042
        assert s.Poly(trace,a).is_irreducible
        assert not sum((K.convert(j)*(u+v)**i for (i,),j in s.Poly(trace,a).terms()),K.zero)
        print("D: transposition verified, trace generates the cubic fixed field.")
    return masks

if __name__=='__main__':
    for case in 'ABCD':
        verify(case)
