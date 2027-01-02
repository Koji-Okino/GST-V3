"""Two further strict bands at k=2M+9+eta, via joint polynomial minors."""
from pathlib import Path
from runpy import run_path
from collections import Counter
from fractions import Fraction
from math import prod, gcd, isqrt

old = run_path(str(Path(__file__).resolve().with_name("bands212.py")))
(N, y, tests, scols, row, piv, specialize, simpledet, linear_roots, dim,
 fmpz_mat, nmod_mat, get, admissible) = (old[k] for k in (
     "N", "y", "tests", "scols", "row", "piv", "specialize", "simpledet", "linear_roots",
     "dim", "fmpz_mat", "nmod_mat", "get", "admissible"))


def modular(A, n, h, e):
    P = 10009
    b = 53 if n is None else n
    c = 313 if h is None else ((2*b-e)*pow(h, -1, P)) % P
    return nmod_mat([[int(a(b, c)) % P for a in r] for r in A], P)


def obstruction(f):
    """A prime avoiding the leading coefficient and admitting no residue root."""
    assert f and f.degrees()[0] <= 0
    a = next(int(t) for (_, j), t in f.to_dict().items() if j == f.degrees()[1])
    for p in range(2, 132):
        if all(p % i for i in range(2, isqrt(p)+1)) and a % p:
            if all(int(f(0, z)) % p for z in range(p)):
                return p
    return 0


divisor_tests = []


def zeros(f,n,h,e,u,cap):
    if h is not None:
        for z in linear_roots(f,0):
            if z.denominator==1 and z>=u:
                yield int(z),h
        return
    if n is not None:
        for c in linear_roots(f,1):
            if c>0:
                z=(2*n-e)/c
                if z.denominator==1 and z>=cap:
                    yield n,int(z)
        return
    i,j=map(int,f.degrees())
    if j==0:
        assert all(z.denominator!=1 or z<u for z in linear_roots(f,0)),f
        return
    # At a zero the reduced denominator H divides a constant leading coefficient.
    top=[(int(a),int(t)) for (a,b),t in f.to_dict().items() if b==j]
    if len(top)==1 and top[0][0]==0:
        lead=abs(top[0][1])
        assert lead
        if e==0:
            while lead%2==0:
                lead//=2
        assert lead<cap
        return
    # Multiply by 2^i H^j and reduce modulo M=2N-e.
    rhs=sum(int(t)*e**int(a)*2**(i-int(a)) for (a,b),t in f.to_dict().items() if b==0)
    C=abs(rhs)
    assert C
    cases=[]
    divisor_tests.append((rhs,cases))
    divisors={v for m in range(1,isqrt(C)+1) if C%m==0 for v in (m,C//m)}
    for M in sorted(divisors):
        if M%2!=e or M<2*u-e:
            continue
        b=(M+e)//2
        z=f.subs({'N':b})
        r=obstruction(z)
        roots=linear_roots(z,1)
        if r:
            assert not roots
        else:
            assert M==2*u-e and roots==[3]
            assert gcd(M,3)>1
        cases.append((M,r))
        yield from zeros(z,b,None,e,u,cap)


def certificate(d,e,n,h,cap,cc,tt,AA,stats):
    # The sentinel 999 removes length truncation in lists of weight <=9.
    u=d-2*e
    H=h or cap
    b=n or 999
    t=d-e-1
    target=dim(d,H,e,b)
    cols=scols(t,H,b)
    tests0=tests(u,H,b)
    ci=[cc.index(z) for z in cols]
    ri=[tt.index(z) for z in tests0]
    A=[[AA[i][j] for j in ci] for i in ri]
    if e==0 and (n,h) in ((3,7),(4,5)):
        # Drop the superfluous restriction on fixed fours in v3.212 (39).
        extra=[z for z in tests(u,H) if z[2]+len(z[3])<=n and z not in tests0]
        assert (len(extra),modular(A,n,h,e).rank())==((5,44) if n==3 else (1,22))
        A.extend([AA[tt.index(z)][j] for j in ci] for z in extra)
        print('Extra tests',len(extra),extra)
    L=modular(A,n,h,e)
    assert L.rank()==target,(d,e,n,h,L.rank(),target)
    key=(d,e,n or '*',h or '*',target)
    if n is not None and h is not None:
        stats['points']+=1
        print(*key,'mod')
        return
    rows,columns=piv(L.transpose()),piv(L)
    D=max(int(A[i][j].degrees()[1]) for i in rows for j in columns)
    C=[[specialize(A[i][j],n,h,e,D) for j in columns] for i in rows]
    a,fs=simpledet(C)
    assert a
    for z,w in [(31,17),(47,29)]:
        left=fmpz_mat([[v(z,w) for v in r] for r in C]).det()
        right=a*prod(f(z,w)**b0 for f,b0 in fs)
        assert left==right
        stats['substitutions']+=1
    suspects=set()
    for f,b0 in fs:
        for m,l in zeros(f,n,h,e,u,cap):
            if admissible(m,l,e):
                suspects.add((m,l))
    for m,l in sorted(suspects):
        assert modular(A,m,l,e).rank()==target
    stats['exceptions']+=len(suspects)
    stats['minors']+=1
    stats['factors']+=len(fs)
    print(*key,'rows',*rows,'cols',*columns,'scale_exp',D if h else 0)
    print('det',a,' '.join('('+str(f)+')^'+str(b0) for f,b0 in fs))
    print('exceptions',sorted(suspects),flush=True)


def main():
    stats=Counter()
    for e in (0,1):
        d=9+e
        u=d-2*e
        cap=u+4
        assert d-e-1<=u and d-e-1-cap+3<0
        cc,tt,AA=get(d,e,cap)
        print('Band',d,e,cap,len(cc),len(tt),dim(d,cap,e),flush=True)
        for n in [None]+list(range(3,u)):
            for h in [None]+list(range(5,cap)):
                if h and e==0 and h%2==0:continue
                if n and h and not admissible(n,h,e):continue
                certificate(d,e,n,h,cap,cc,tt,AA,stats)
    assert [a for a, _ in divisor_tests]==[-940032,31104000]
    assert [len(cases) for _,cases in divisor_tests]==[82,20]
    for rhs,cases in divisor_tests:
        print('Divisibility RHS',rhs,'pairs (M, prime), 0 for sole rational root c=3',cases)
    print('Totals',sorted(stats.items()))


def direct():
    # Same test indices, direct signed subsets, without pole expansion or elimination.
    from itertools import product
    from functools import lru_cache
    from math import factorial
    @lru_cache(None)
    def ft(a,b):
        assert b>=0
        return prod((a-i for i in range(b)),start=1)
    @lru_cache(None)
    def raw(D,m,c,n):
        if any(i<j for i,j in zip(D,m)):
            return 0
        return prod(ft(i,j) for i,j in zip(D,m))*ft(c,sum(D)-sum(m))/ft(c,sum(D)-n+1)
    entries=subsets=rows=0
    n,h=4,13
    for M,values in [(8,[9]),(7,[8])]:
        c=Fraction(M,h)
        for u in values:
            t=u+2*n-1-M
            cols=scols(t,h,n)
            J=t//2
            multipliers=[tuple(((2,)*(n+j-len(a))+a).count(i) for i in range(2,h+1))
                         for j,a in cols]
            for test in tests(u,h,n):
                f2=test[1]
                fixed=(2,)*f2+(3,)*test[0]+(4,)*test[4]
                groups=[((3,3),(2,2,2))]*test[2]+[((i+4,),(2,i+2)) for i in test[3]]
                L=len(groups)
                groups+=[((4,),(2,2))]*(n-L)
                x=c+n-len(fixed)-sum(len(a) for a,b in groups)
                coeff=ft(x,n+1)/((-1)**n*factorial(n))
                coeff*=ft(n,L)*ft(x+J,J)*ft(2*c-n+J,J)*ft(2*c,u)/ft(2*c,n)
                sums=[Fraction(0) for _ in cols]
                for mask in product((0,1),repeat=n):
                    D=fixed+tuple(i for g,b in zip(groups,mask) for i in g[b])
                    assert sum(D)==4*n+u
                    d=tuple(D.count(i) for i in range(2,h+1))
                    for i,m in enumerate(multipliers):
                        sums[i]+=(-1)**sum(mask)*raw(d,m,c,n)
                    subsets+=1
                for z,(j,_),poly in zip(sums,cols,row(test,cols,u)):
                    assert coeff*factorial(j)*z==sum(int(w)*n**int(r)*c**int(s)
                                                   for (r,s),w in poly.to_dict().items())
                    entries+=1
                rows+=1
    print('Direct rational rows subsets entries',rows,subsets,entries)


if __name__=='__main__':
    assert all(10009%i for i in range(2,101))
    direct()

    main()

