"""Rational ranks of the affine slice samples and truncated Euler relations.

Use all nonnegative anchors with discounted cost at most t, including
those with more than s entries. Clear denominators before taking ranks.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import gcd, prod
from flint import fmpz_mat


def symbols(H, s, t):
    """Exponents of parts 2,...,H with length s and excess at most t."""
    if t < 0:
        return
    if H == 2:
        yield (s,)
        return
    for a in range(min(s, t//(H-2))+1):
        for m in symbols(H-1, s-a, t-(H-2)*a):
            yield m+(a,)


def anchors(H, t):
    if H == 5:
        yield ()
        return
    for a in range(t//(H-3)+1):
        for m in anchors(H-1, t-(H-3)*a):
            yield m+(a,)


def samples(H, s, t, k, M):
    """Return H*d, checking the two equations and the interpolation budget."""
    for a in anchors(H, t):
        h = range(6, H+1)
        w = sum(i*j for i, j in zip(h, a))
        cost = w-3*sum(a)
        u = k-w-4*s
        n = s-sum(a)
        if n >= 0:
            r = min(t-cost, n)
            assert u >= 3*r+3*min(r, (t-cost)//2)+3
        L = M+H*n
        for b in range(u%2, u//3+1, 2):
            for z in range(min(s, b)+1):
                d2 = 2*L-H*((k-w+b)//2-z)
                d4 = H*((k-w-b)//2-z)-L
                d = (d2, H*(b-z), d4, H*z)+tuple(H*j for j in a)
                assert sum(d) == M+H*s
                assert sum(i*j for i, j in enumerate(d, 2)) == k*H
                yield d


def check(H, s, t, k):
    M = k-1-2*s-t
    assert gcd(M, H) == 1 and 6*(k-3) >= 17*(2*s+t)
    names = list(symbols(H, s, t))
    index = {m:i for i, m in enumerate(names)}
    rel = []
    for m in symbols(H, s-1, t-(H-3)):
        w = sum(i*j for i, j in enumerate(m, 2))
        row = [0]*len(names)
        for i in range(2, H+1):
            coeff = i*(M+H)-H*(k-w)
            n = list(m)
            n[i-2] += 1
            if coeff:
                row[index[tuple(n)]] = coeff
            else:
                assert i == H and w == k-M-H
        rel.append(row)
    # Evaluate H^s times each falling monomial, using only integers.
    sparse = [[(i, j) for i, j in enumerate(m) if j] for m in names]
    rows = []
    for d in samples(H, s, t, k, M):
        table = []
        for x in d:
            f = [1]
            for j in range(s):
                f.append(f[-1]*(x-H*j))
            table.append(f)
        rows.append([prod(table[i][j] for i, j in m) for m in sparse])
    A = fmpz_mat(rows)
    if rel:
        C = fmpz_mat(rel)
        assert C.rank() == len(rel) and not (A*C.transpose())
    rank = A.rank()
    assert rank+len(rel) == len(names), (H, s, t, k)
    return 1, int(t >= H-3), len(rows), len(names), len(rel), rank


def arithmetic():
    counts = [0]*3
    for s in range(101):
        for t in range(201):
            r = min(t, s)
            slack = 17*(2*s+t)-6*(4*s+3*r+3*min(r, t//2))
            i = 0 if t <= s else 1 if t <= 2*s else 2
            assert slack >= (10*(s-t), 8*(t-s), 17*t-26*s)[i] >= 0
            counts[i] += 1
    for h in range(6, 101):
        assert 17*(h-1)-6*(h+4) == 11*h-41 > 0
    print('Slack tests by region and by height', *counts, 95)


if __name__ == '__main__':
    arithmetic()
    print('H slices with_relations samples symbols relations rank')
    totals = [0]*6
    for H in range(5, 11):
        counts = [0]*6
        for s in range(1, 7):
            for t in range(11):
                k = (17*(2*s+t)+5)//6+3
                while gcd(k-1-2*s-t, H) != 1:
                    k += 1
                counts = [x+y for x,y in zip(counts, check(H,s,t,k))]
        print(H, *counts)
        totals = [x+y for x,y in zip(totals, counts)]
    print('Totals', *totals)


def direct_grid(p, H, M, k):
    """Work on the original grid of integer partitions, without slice probes.

    In v_m multiply each column by d! H^length(d) and each row by
    H^(-length(m)). Multinomial expansion then gives the integer entries
    below. All four ranks are taken over the rationals.
    """
    assert gcd(M,H)==1 and (M-p-1)*H-2*M>max(M,H)
    def wt(a):
        return sum(i*j for i,j in enumerate(a,2))
    def tuples(w):
        for s in range(w//2+1):
            yield from symbols(H,s,w-2*s)

    points=[d for d in tuples(k) if wt(d)==k]
    lengths=list(map(sum,points))
    falling=[[1] for _ in range(k//2+1)]
    for i,values in enumerate(falling):
        for j in range(i):
            values.append((i-j)*values[-1])
    factors=[1]
    for j in range(k//2):
        factors.append(factors[-1]*(M-H*j))
    low,high,both=[],[],[]
    cutoff=0
    for m in tuples(k):
        w,s=wt(m),sum(m)
        if s<=p and w<k-M:
            cutoff+=1
        if s<p and w<=k-M-H:
            cutoff-=1
        if s>p and w>=k-M:
            continue
        row=[factors[l-s]*prod(falling[x][y] for x,y in zip(d,m))
             if all(x>=y for x,y in zip(d,m)) else 0
             for d,l in zip(points,lengths)]
        if s<=p:low.append(row)
        if w<k-M:high.append(row)
        if w<k-M and s<=p:both.append(row)
    Y,S,Z,U=[fmpz_mat(rows).rank() for rows in [low,high,both,low+high]]
    i=Y+S-U
    assert Y==sum(d[1]//2+sum(d[2:])<=p for d in points)
    if M>2*p:
        assert k<=M+2*p+6 or 11*k+1<=17*M
        assert i==Z==cutoff
    else:
        assert k<=4*p+7 and U==len(points)
    print(p,H,M,k,len(points),Y,S,Z,U,i,cutoff,i-cutoff)


if __name__=="__main__":
    print("Original grid p H M k P Y S Z sum intersection cutoff signed_difference")
    for p,H,M in [(3,5,24),(4,5,29),(2,6,23),(3,6,25),(2,7,22)]:
        k=(17*M-1)//11
        assert k>M+2*p+6
        direct_grid(p,H,M,k)
    for p,H,M in [(3,5,11),(3,6,11),(3,7,8),(3,7,9),(4,7,9)]:
        for r in (5,6):
            direct_grid(p,H,M,M+2*p+r)
    for p,H,M in [(4,9,8),(4,15,7)]:
        for k in range(4*p+4,4*p+8):
            direct_grid(p,H,M,k)
    print("Original grid checks",5,10,8)
