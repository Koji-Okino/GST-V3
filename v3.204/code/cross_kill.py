"""Alternate exact certificate for (44)-(52), in Z[a,h].

No inputs from kill204.py, tail204.py or their transcripts. We use separate
branch expansions, exterior products of columns, and truncated multiplication
after scaling the inner parameter. We share the paper's choice of witnesses
and FLINT polynomial arithmetic with the primary computation.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from functools import cache, reduce
from itertools import combinations
from math import comb, factorial, gcd, isqrt, prod
from flint import fmpz_mpoly_ctx

# x denotes y on the pure branch, v on the mixed branch and X in (48).
ring = fmpz_mpoly_ctx.get(("a","h","x"))
a,h,x = ring.gens()
one,zero = a**0, a*0


def partitions(n, low=1):
    if n == 0:
        yield ()
    for i in range(low, n+1):
        for p in partitions(n-i, i):
            yield (i,) + p


def coefficients(f, indexes):
    out = {j:{} for j in indexes}
    for (r,t,i), c in f.terms():
        if i in out:
            out[i][r,t,0] = c
    return [ring.from_dict(d) for d in out.values()]


def subdeterminants(B, rows, columns):
    """Wedge the columns successively, retaining all maximal row minors."""
    prev = {():one}
    for i,col in enumerate(columns):
        layer = {}
        for S in combinations(rows, i+1):
            layer[S] = sum((-1)**(i-k)*B[j][col]*prev[S[:k]+S[k+1:]]
                           for k,j in enumerate(S))
        prev = layer
    return prev


@cache
def pure_power(i):
    # Power sum of the two roots of Z^2-Z+x, by the binomial formula.
    return sum((-x)**k * (i*comb(i-k,k)//(i-k)) for k in range(i//2+1))


@cache
def paths(b,j):
    """g_b coefficient in g_j by weighted walks in (40), starting at b."""
    if b == j:
        return one
    if b > j:
        return zero
    total = zero
    if b:
        total += h*(h+b-a)*paths(b+1,j)
    if b+2 <= j:
        total += h*h*(h+b+1)*(2*a-h-b)*x*paths(b+2,j)
    return total


def branch(s, tail, label, b):
    """Differentiate a row and specialize on just one branch.

    The two pure labels are 0,1. Label 2 uses the normalized mixed
    coefficients directly from (1-z)^a(1-vz), with u=1 and w=0.
    """
    j,p = label

    def power(i):
        if i == 0:
            return h
        return a+x**i if b == 2 else a*pure_power(i)

    @cache
    def series(l):
        if not tail:
            return one
        adjust = prod(h+i for i in range(l+1,s+1))
        if b != 2:
            return adjust*paths(b,l)
        prefix = prod(h+i-a for i in range(l-1))
        return adjust*h**l*prefix*(h+l-1-a-x*(h+l))

    # Keep the product and its differential as a pair.
    f = series(j)
    d = (j-1)*h*series(j-1) if j >= 2 else zero
    for i in p:
        d = d*power(i) + f*i*power(i-1)
        f *= power(i)
    return d


def matrix(s, tail=True):
    labels = [(j,p) for j in (range(1,s+1) if tail else [0])
              for p in partitions(s-j)]
    cols = []
    for b in ([0,1,2] if tail else [0,2]):
        coeff = [coefficients(branch(s,tail,p,b), range(s)) for p in labels]
        cols.extend(c for c in zip(*coeff) if any(c))
    return labels, list(zip(*cols))


def witness(s, tail, rows, cols):
    labels,B = matrix(s,tail)
    # All column contents scale the maximal minors by one common factor.
    # Compute them on the original entries and cancel only at the end.
    minors = subdeterminants(B,rows,cols)
    vals = [(-1)**i * minors[rows[:i]+rows[i+1:]] for i in range(len(rows))]
    common = reduce(lambda p,q:p.gcd(q), vals)
    assert common
    vec = [f//common for f in vals]
    assert [c*common for c in vec] == vals
    for column in zip(*B):
        assert not sum(c*column[r] for c,r in zip(vec,rows))
    name = ("U" if tail else "V") + str(s)
    print(name,"verified all",len(B[0]),"columns on",len(rows),"rows")
    return {labels[r]:c for r,c in zip(rows,vec) if c}


def multiply(F,G):
    out = {}
    for (i,p),c in F.items():
        for (j,q),d in G.items():
            key = (i+j,tuple(sorted(p+q)))
            out[key] = out.get(key,zero) + c*d
    return out


def tests():
    for s, rows, cols in [(4,(0,1,3,5),(0,1,2,5)),
                          (5,(0,1,2,5,6,8),(0,1,2,3,6,7))]:
        _,B = matrix(s)
        yield s,subdeterminants(B,rows,cols)[rows]
    U = witness(6,True,(0,1,2,3,4,7,8,9,14),(0,1,2,3,4,7,8,9))
    G = witness(7,True,(0,1,2,3,4,5,11,12,13,14,15),(0,1,2,3,4,5,8,9,10,11))
    V = witness(7,False,(0,1,2,3,4,5,7,8,6),(0,1,2,3,6,7,8,9))
    yield 6,functional(6,5,U)
    yield 7,functional(7,5,G)
    for s,P,R in [
        (8,{(0,(2,)):h,(0,(1,1)):-1},{(1,()):1}),
        (9,{(0,(3,)):h*h,(0,(1,2)):-3*h,(0,(1,1,1)):2},
           {(2,()):1,(1,(1,)):-1})]:
        F,Z = multiply(U,P),multiply(V,R)
        yield s,(functional(s,5,F)*functional(s,7,Z)
                 -functional(s,7,F)*functional(s,5,Z))


# Substitute t <- (h-a)t before expanding (48) and multiply in
# Z[a,h,x][t]/(t^(n+1)). A tail term carries the remaining scale in (49).
L, Y = h-a, a*x+1


@cache
def tail_series(s,j,n):
    def rho(i):
        return prod(k-a for k in range(i))*(factorial(n)//factorial(i))
    series = [zero]*(n+1)
    for l in range(n+1):
        inner = rho(l)*x**l - (rho(l-1)*x**(l-1) if l else 0)
        ratio = (prod(h+i-a for i in range(1-n,j-l))
                 * prod(h+i for i in range(j-l+1,s+1)))
        factor = h**j * inner * L**l * ratio
        for m in range(n-l+1):
            outer = prod(h+j-l-i for i in range(m))*(factorial(n)//factorial(m))
            series[l+m] += factor * Y**m * outer
    return series


@cache
def moment(i):
    values = [a * comb(i,k) * Y**k for k in range(i+1)]
    values[i] += L**i*(a*x**i+1)
    return values


def functional(s,n,F):
    row = zero
    for (j,p),c in F.items():
        v = tail_series(s,j,n)
        for i in p:
            v = [sum(b*v[r-k] for k,b in enumerate(moment(i)[:r+1]))
                 for r in range(n+1)]
        row += c*v[n]
    assert row.degrees()[2] <= n
    cols = [0,*range(2,n-1)]
    def centered(i):
        return a*(L*x-Y)**i + (L-Y)**i + (L-a-1)*(-Y)**i
    forms = [prod(centered(i) for i in p) for p in partitions(n,2)]
    M = [coefficients(t,cols) for t in forms+[row]]
    ids = tuple(range(len(cols)))
    return subdeterminants(M,ids,ids)[ids]


def factor_table(s):
    """Expected signed products. Irreducibility is unnecessary."""
    if s == 4:
        return -6, [a-1,2*a-h,3*a-h,a,a] + [h]*9 + [
            h+i for i,p in enumerate([0,2,3,3,4]) for _ in range(p)]
    if s == 5:
        return -96, [a+1,4*a-h,a-1,a-1,2*a-h,2*a-h] + [a]*5 + [h]*15 + [
            h+i for i,p in enumerate([0,3,4,5,6,6]) for _ in range(p)]
    q6 = (168*a**4 + (84*h**2-76*h+180)*a**3
          + (-66*h**3+12*h**2+6*h+48)*a**2
          + (12*h**4+25*h**3-55*h**2+22*h)*a - 9*h**4+19*h**3-10*h**2)
    q7 = (96*a**4 + (72-42*h)*a**3 + (-17*h**2+11*h+12)*a**2
          + (7*h**3-18*h**2+11*h)*a + h**3-h**2)
    q8 = 16*a**3 + (38-11*h)*a**2 + (2*h**2-18*h+15)*a + h**2-h
    q9 = (160*a**4 + (380-176*h)*a**3 + (54*h**2-202*h+150)*a**2
          + (-3*h**3+2*h**2-h)*a + 2*h**3-2*h**2)
    if s <= 7:
        factors = ([h+i for i in range(1,s+1)] + [a-h+i for i in (1,2,3,4,4)]
                   + [a-1,2*a-1,2*a-h+1,a,a] + [h]*6 + [a-h]*(s+4))
        return (-144000,factors+[q6]) if s == 6 else (144000,factors+[q7])
    factors = ([h-1,a-2,a-h+5,2*a-h+2,3*a-1,3*a-h+1,q6]
               + [h+i for i in range(1,s+1)] + [h+i for i in range(1,s+1) if i != s-7]
               + [a-h+i for i in (1,2,3,6)]*2 + [2*a-1]*2 + [a-1,a-h+4]*3
               + [2*a-h+1]*4 + [a]*7 + [h]*14 + [a-h]*35)
    if s == 8:
        return -256048128000000,factors+[q8]
    return -51209625600000,factors+[2*a-h,q9]


def divisors(b):
    for i in range(1,isqrt(abs(b))+1):
        if b%i == 0:
            yield i
            if i*i != abs(b):
                yield abs(b)//i


def exclude(p):
    """Check all M dividing the leading coefficient, then all positive
    H dividing the lowest nonzero coefficient after specialization."""
    m,_,u = p.degrees()
    assert u == 0
    if m == 0:
        assert p in [h+i for i in range(-1,10)]
        return
    b = int(p.leading_coefficient())
    assert 1 <= abs(b) <= 168
    assert (p-b*a**m).degrees()[0] < m
    for M in divisors(b):
        if M < 5:
            continue
        Q = {}
        for (i,j,_),c in p.terms():
            Q[i+j] = Q.get(i+j,0) + int(c)*M**(m-i)
        assert any(Q.values())
        k = min(i for i,c in Q.items() if c)
        for H in divisors(Q[k]):
            if H >= 4 and gcd(M,H) == 1 and M*H-2*M-3*H > max(M,H):
                assert sum(c*H**i for i,c in Q.items())


def main():
    for s,f in tests():
        sign, factors = factor_table(s)
        assert f == sign*prod(factors)
        for p in factors:
            exclude(p)
        nonlinear = [(int(p.degrees()[0]),abs(int(p.leading_coefficient())))
                     for p in factors if p.total_degree()>1]
        assert nonlinear == {6:[(4,168)],7:[(4,96)],8:[(4,168),(3,16)],
                             9:[(4,168),(4,160)]}.get(s,[])
        print("s",s,"signed constant",sign,"factors with multiplicity",len(factors))
    print("Two joint minors, three kernels and four transverse identities verified.")


if __name__ == "__main__":
    main()
