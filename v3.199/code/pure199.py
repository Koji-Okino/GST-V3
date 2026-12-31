"""Pure complements. Direct integer tests in the centered polynomial presentation.

A = K[z_2,...,z_M]/(negative coefficients of Z^(H/M)).
Rows use T as a part of size one. All operations are exact in characteristic zero.
"""
from collections import Counter
from functools import cache
from math import comb, factorial, gcd, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))


@cache
def parts(n, M, lo=1):
    if n == 0:
        return ((),)
    return tuple((i,)+b for i in range(lo, min(n, M)+1)
                 for b in parts(n-i, M, i))


def shift(u, row, scalar=1):
    return {tuple(sorted(u+v)):scalar*c for v,c in row.items()}


def derivative(row):
    return {v[1:]:v.count(1)*c for v,c in row.items() if v and v[0]==1}


def tail(H, M, w):
    # Common denominator M^w w! for [s^w](1+sum z_j s^j)^(H/M).
    row = {}
    for u in parts(w, M, 2):
        n = len(u)
        factor = factorial(w)//prod(factorial(v) for v in Counter(u).values())
        row[u] = factor * M**(w-n) * prod(H-j*M for j in range(n))
    return row


def add(basis, row):
    """Fraction-free echelon insertion, with primitive integer rows."""
    r = row.copy()
    while r:
        v = max(r)
        if v not in basis:
            g = gcd(*r.values())
            basis[v] = {s:c//g for s,c in r.items()}
            return 1
        b = basis[v]
        g = gcd(b[v],r[v])
        u, w = b[v]//g, r[v]//g
        r = {s:c*u for s,c in r.items()}
        for s,c in b.items():
            r[s] = r.get(s,0)-w*c
            if not r[s]:
                del r[s]
        if r:
            g = gcd(*r.values())
            if g > 1:
                r = {s:c//g for s,c in r.items()}
    return 0


def trial(H, M, p, bound):
    q = H*M-H-M-p*H
    assert q > 0 and gcd(H,M)==1 and 0 < p < M
    D = M-p
    d = [{(1,)*j:comb(M,j)} for j in range(M+1)]
    for j in range(2,M+1):
        for b in range(2,j+1):
            d[j][(1,)*(j-b)+(b,)] = comb(M-b,j-b)
    for j in range(1,M+1):
        assert derivative(d[j]) == shift((),d[j-1],M-j+1)
    tails = [(w,tail(H,M,w)) for w in range(H+1,min(H+M,bound+1))]
    expected = list(range(M,min(2*p,H+M-2)+1))
    assert bound >= max([M]+expected)
    gens, profile = [], []
    rec = boundary = 0
    for w in range(p,bound+1):
        # Denominator in weight w. Use the actual derivative of each multiple.
        den = {}
        for h,row in tails:
            for u in parts(w-h,M):
                add(den,shift(u,row))
        for j in range(p+1,M+1):
            for u in parts(w+1-j,M):
                add(den,derivative(shift(u,d[j])))
        # Compare every shifted generator with the single-generator reduction.
        for j in range(p,M+1):
            if w < j:
                continue
            r = Counter(shift((1,)*(w-j),d[j],comb(w-p,j-p)))
            r.subtract(shift((1,)*(w-p),d[p],(-1)**(j-p)*comb(D,j-p)))
            assert not add(den,{v:c for v,c in r.items() if c})
            rec += 1
        if M == 2*p and w > M:
            b = w-M
            if 2 <= b <= M:
                row = Counter(shift((b,)+(1,)*p,d[p],p**(b//2)))
                if b%2 == 0:
                    row.subtract(shift((2,)*(b//2)+(1,)*p,d[p],comb(p,b//2)))
                assert not add(den,{v:c for v,c in row.items() if c})
                boundary += 1
            if b == H-1:
                assert not add(den,shift((2,)*((H-1)//2)+(1,)*p,d[p]))
                boundary += 1
        # Adjoin A_+ times the numerator, then the entire numerator.
        span = den.copy()
        for j in range(p,M+1):
            for u in parts(w-j,M):
                if u and u[-1]>1:
                    add(span,shift(u,d[j]))
        enlarged = span.copy()
        for j in range(p,min(w,M)+1):
            add(enlarged,shift((1,)*(w-j),d[j]))
        gain = len(enlarged)-len(span)
        assert gain == int(w in expected)
        if gain:
            assert add(span,shift((1,)*(w-M),d[M]))
            gens.append(w)
        dimension = len(enlarged)-len(den)
        if M == 2*p:
            assert dimension == int(M <= w <= M+H-3 and (w-M)%2==0)
        if dimension:
            profile.append((w,dimension))
        # Check generation by all centered multiples of predicted classes.
        test = den.copy()
        for h in expected:
            for u in parts(w-h,M,2):
                add(test,shift((1,)*(h-M)+u,d[M]))
        assert len(test) == len(enlarged)
    assert gens == expected
    print("H M p q",H,M,p,q,"through",bound,"minimal weights",gens,
          "nonzero Q dimensions",profile)
    return bound-p+1,rec,boundary


def boundary_pivots():
    # Compare two product relations after clearing the row denominators.
    count = 0
    for p in range(2,101):
        for h in range(3,2*p+1):
            def pair(t):
                # Values of the two coefficients with a common denominator.
                a = comb(p+h,t)
                x = a*comb(2*p,p-t)-(-1)**t*comb(p,t)*comb(2*p,p)
                y = a*(comb(2*p-h,p-t)-(-1)**t*comb(2*p-h,p))
                return x,y
            x,y = pair(1)
            u,v = pair(max(2,h-p))
            assert x*v != y*u
            count += 1
    return count


def syzygies():
    # Evaluate each additional row on the proposed separating functional.
    count = 0
    for M in range(3,33):
        for H in range(2,32):
            if gcd(M,H)!=1:
                continue
            for p in range(1,M-1):
                if H*M-H-M-p*H<=0:
                    continue
                for w in range(M,min(2*p,H+M-2)+1):
                    for l in range(H+p,w+1):
                        assert not sum(((H+M)*j-M*l)*comb(H,l-j)*
                                       (-1)**(M-j)*comb(w-j,M-j)
                                       for j in range(max(p,l-H),min(M,l)+1))
                        count += 1
    return count


if __name__ == "__main__":
    tests = [(3,10,2,11),(4,11,4,12),(11,5,2,12),(5,6,3,12),
             (7,6,3,14),(9,4,2,14),(11,6,3,16),(6,11,6,14),
             (7,10,6,14),(8,9,5,14),(3,14,8,16),(4,11,7,14)]
    out = [trial(*case) for case in tests]
    print("Pure cases",len(out),"weights, reductions, boundary checks",
          *map(sum,zip(*out)))
    print("Boundary pivots",boundary_pivots())
    print("Additional syzygy evaluations",syzygies())
