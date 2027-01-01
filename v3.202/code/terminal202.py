"""Verify the last two quotients using two truncated Taylor branches over Q.

This checks their consequences after the pure one-step presentation. Start
with D=1+u*T*t in the Taylor coordinates of the branch of degree u. Convert
to degree M or H and undo translation. Compute the centered images by
multiplying by the actual coefficients of the centered degree M polynomial.
Rank in each weight uses both projections, including after one truncates.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from fractions import Fraction as F
from math import comb, gcd


def choose_power(d, u, k):
    c = F(1)
    for j in range(k):
        c *= F(d-j*u, j+1)
    return c


def coefficients(d, u, cap):
    # [X^(d-k)] in the translated-back polynomial after stripping T^k.
    a = [choose_power(d, u, k) for k in range(d+1)]
    return [sum(a[j] * (-1)**(k-j) * comb(d-j, k-j)
                for j in range(k+1)) if k <= min(cap, d) else F(0)
            for k in range(cap+1)]


def powers(d, coeff, cap):
    # Newton sums divided by d. Use the full recurrence through truncation.
    p = [F(1)]
    for k in range(1, cap+1):
        p.append(-F(k, d)*coeff[k]-sum(coeff[j]*p[k-j] for j in range(1, k)))
    return p


def basis(rows):
    out = []
    for a,b in rows:
        if a or b:
            if not out:
                out.append((a,b))
            elif a*out[0][1] != b*out[0][0]:
                out.append((a,b))
                break
    return out


def check(M, H):
    caps = (H, M)
    centers = []
    hi = max(caps)
    for u, cap in zip((M,H), caps):
        assert choose_power(cap, u, 2)
        C = coefficients(M, u, cap)
        V = coefficients(H, u, cap)
        assert C[1] == V[1] == 0
        p = powers(M, C, cap)
        assert p == powers(H, V, cap)
        for k in range(1, cap+1):
            assert p[k] == F((u-1)+(-1)**k*(u-1)**k, u)
        centers.append(C + [F(0)] * (hi-cap))
    G, E, defect = [[(1,1)]], [[(1,1)]], []
    for w in range(1, hi+1):
        for space, low in ((G,2), (E,1)):
            def rows():
                for k in range(low, min(w,M)+1):
                    c = (1,1) if k==1 else (centers[0][k], centers[1][k])
                    for a,b in space[w-k]:
                        yield (a*c[0] if w<=H else 0, b*c[1] if w<=M else 0)
            space.append(basis(rows()))
        assert len(E[w]) == (w<=H)+(w<=M)-(w==1)
        assert len(G[w]) == len(E[w])-(1<=w<=3)
        # Differentiation at T=0 in the common quotient records weight one.
        dim = len(E[w])-int(w==1)-len(G[w])
        if dim:
            defect.append((w-1,dim))
    assert defect == [(1,1), (2,1)]
    return hi+1


def main():
    count = gaps = weights = 0
    for M in range(5,26):
        for H in range(4,26):
            if gcd(M,H)!=1:
                continue
            cases = [(n,s) for n in range(3,M-1) for s in range(2,n)
                     if n*H-s*M > max(M,H)]
            if cases:
                count += 1
                gaps += len(cases)
                weights += check(M,H)
    print("Degree pairs",count,"mixed parameters",gaps,"weights",weights)
    print("Terminal defect in every pair: x + x^2")


if __name__ == "__main__":
    main()

# A second verification, directly from the Laurent expansions.
# It uses neither the Taylor branches nor their centered parameterizations.
def terminal_from_laurent(e, m):
    from collections import Counter
    from functools import cache
    from math import factorial, prod
    from flint import fmpz_mat

    f = e*m-e-m
    top = f+1

    @cache
    def mons(d, lo=2):
        if d == 0:
            return ((),)
        return tuple((i,)+a for i in range(lo,min(d,e)+1)
                     for a in mons(d-i,i))

    @cache
    def expansion(v, k, d):
        # [T^(v-k)] W^(v/e), multiplied by e^h h! with h=floor(d/2).
        # Each output weight d has ONE common scale across the whole map.
        assert 0 <= k <= d
        h = d//2
        out = []
        for a in mons(k):
            b = len(a)
            coef = factorial(h)//prod(factorial(t) for t in Counter(a).values())
            coef *= e**(h-b)*prod(v-e*t for t in range(b))
            out.append((a,coef))
        return out

    @cache
    def dual(d):
        # All weighted multiples of the defining m-tail relations in A_d.
        cols = {a:i for i,a in enumerate(mons(d))}
        rows = [(k,b) for k in range(m+1,min(m+e-1,d)+1) for b in mons(d-k)]
        rel = fmpz_mat(len(rows),len(cols))
        for row,(k,b) in enumerate(rows):
            for a,c in expansion(m,k,d):
                rel[row,cols[tuple(sorted(a+b))]] = c
        kernel, dim = rel.nullspace()
        return cols,kernel,dim

    # No variables of A have weight greater than e. These e zero spaces
    # prove all higher spaces vanish, without assuming a socle formula.
    assert dual(top)[2] == 1
    for d in range(top+1,top+e+1):
        assert dual(d)[2] == 0

    def ambient(w):
        return [(w-d,a) for d in range(w+1) for a in mons(d)]

    def negative(vs,w,first=False):
        # The output at T^(-k) lies in A_d, d=v+w+k. Pair every
        # coefficient with a basis of the annihilator of the relations.
        domain = ambient(w)
        maps = []
        for v in vs:
            for k in range(1,min(1 if first else top,top-v-w)+1):
                d = v+w+k
                cols, kernel, dim = dual(d)
                for j in range(dim):
                    row = []
                    for t,b in domain:
                        row.append(sum(c*kernel[cols[tuple(sorted(a+b))],j]
                                       for a,c in expansion(v,v+k+t,d)))
                    maps.append(row)
        return fmpz_mat(maps) if maps else fmpz_mat(0,len(domain))

    # The two kernels below are taken in the free weighted polynomial
    # spaces, before quotienting by relations of A. This gives the same
    # defect: every target relation has a primitive in the source relations.
    assert negative((f-e,f-m),0).rank() == 1
    defect = []
    for w in range(m+1):
        src = ambient(w+1)
        tgt = {a:i for i,a in enumerate(ambient(w))}
        D = fmpz_mat(len(tgt),len(src))
        for i,(t,b) in enumerate(src):
            if t:
                D[tgt[t-1,b],i] = t
        both = negative((f-e,f-m),w+1)
        final = negative((f,),w)
        lifts, _ = both.nullspace()
        image = D*lifts
        assert (final*image).is_zero()
        assert final.rank() == int(w==0)
        assert both.rank() == int(w<e)+int(w<m)-int(w==0)
        defect.append(len(tgt)-final.rank()-image.rank())
    # For w>m the two source tests and the target test have empty output
    # since d>top. The derivative between the free spaces is then onto.
    assert defect == [0,1,1]+[0]*(m-2)
    # Compare (33) with one differentiation, directly from simultaneous
    # kernels. Take all mixed q above m, using the smaller base e.
    for i in range(1,m-1):
        for j in range(1,e-1):
            q = f-i*e-j*m
            if q <= m:
                continue
            S = f-q
            B,E,Q,C = [],[],[],[dual(d)[2] for d in range(top+1)]
            for w in range(S+1):
                src = ambient(w+1)
                tgt = {a:i for i,a in enumerate(ambient(w))}
                D = fmpz_mat(len(tgt),len(src))
                for r,(t,b) in enumerate(src):
                    if t:
                        D[tgt[t-1,b],r] = t
                nxt = negative((q+e,q+m),w)
                lifts,_ = negative((q,),w+1).nullspace()
                image = D*lifts
                assert (nxt*image).is_zero()
                B.append(negative((q,),w).rank())
                E.append(nxt.rank())
                Q.append(len(tgt)-E[-1]-image.rank())
                C[q+w+1] -= negative((q,),w,True).rank()
            assert B == B[::-1] and B[-1] == 1 and min(C)>=0
            assert E[-1] == Q[-1] == 0
            for w in range(S+1):
                extra = dual(q+w+1)[2]-C[q+w+1]
                t = S-1-w
                assert (Q[t] if t>=0 else 0) == B[w] - (E[t] if t>=0 else 0) - extra
            while not C[-1]:
                C.pop()
            print('First',e,m,q,'B',*B,'E',*E,'Q',*Q,'C',*C,flush=True)
    return len(defect)


def terminal_grid():
    # f-e-m is the largest mixed gap. Include exactly the degree pairs
    # admitting a mixed gap above m in the indicated socle-weight bound.
    pairs = [(e,m) for e in range(4,31) for m in range(e+1,31)
             if gcd(e,m)==1 and (e-1)*(m-1)<=36 and e*m-2*e-2*m>m]
    print("Laurent matrices: e m output_weights")
    weights = 0
    for e,m in pairs:
        count = terminal_from_laurent(e,m)
        print(e,m,count)
        weights += count
    print("Laurent pairs",len(pairs),"weights",weights,"defect x + x^2")


if __name__ == "__main__":
    terminal_grid()
