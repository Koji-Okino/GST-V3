"""Supplement to Theorem 3. Work in the free algebra S through weight ten.

Fixed pairs use b_j and the original node polynomial E directly. For each
unbounded family use the B_j of (27), so the node map is independent of t.
At every weight we compute N by rational evaluation matrices, then compare
candidate rows modulo S_+ N + J_H + J_M. No moment formulas are tested here.
"""
from collections import Counter
from functools import cache
from math import factorial, gcd, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_poly as P


@cache
def parts(n, bound=10):
    if not n:
        return [()]
    return [p + (k,) for k in range(1, min(bound, n) + 1)
            for p in parts(n-k, k)]


def valid(h, m):
    return gcd(h, m) == 1 and h*m > 3*h + 2*m


def standard(p):
    return max(p, default=0) <= 5 and sum(i > 3 for i in p) <= 1


def node(p, c):
    # c=None means use (27). Otherwise use (-1)^j b_j from E(z).
    # Homogeneity determines the exponent of v from those of B_1,B_2
    # (respectively s,p). The common sign (-1)^weight is immaterial.
    out = {(0, 0): Q(1)}
    for j in p:
        nxt = {}
        for (a, b), x in out.items():
            for i in range(min(j, 2)+1):
                if c is None:
                    factor = Q(1, j-i) if j > 2 else Q(i == j)
                else:
                    d = j-i
                    factor = prod((c-l for l in range(d)), start=Q(1))/factorial(d)
                k = (a + (i == 1), b + (i == 2))
                nxt[k] = nxt.get(k, 0) + factor*x
        out = nxt
    return out


@cache
def kernel(n, c):
    # The standard monomials are placed first. RREF gives an expression
    # for every nonstandard image, hence a basis of the entire kernel.
    basis = parts(n)
    nodes = [(a, b) for b in range(n//2+1) for a in range(n+1-2*b)]
    lead = [i for i, p in enumerate(basis) if standard(p)]
    src = lead + [i for i, p in enumerate(basis) if not standard(p)]
    cols = [node(basis[i], c) for i in src]
    R, k = Mat([[ev.get(u, 0) for ev in cols] for u in nodes]).rref()
    assert k == len(lead) and all(R[i, i] == 1 for i in range(k))
    ker = {}
    for j in range(k, len(src)):
        v = [0]*len(src)
        v[src[j]] = 1
        for i in range(k):
            v[lead[i]] = -R[i, j]
        ker[basis[src[j]]] = v
    return ker


def rows(n, H, M, c):
    # Either H or M may be None, meaning the variable t >= 10.
    basis = parts(n)
    m = len(basis)
    index = {p: i for i, p in enumerate(basis)}

    def col(p, w):
        return index[tuple(sorted(p+w))]

    for j in range(1, n+1):
        for u in kernel(n-j, c).values():
            v = [0]*m
            for p, x in zip(parts(n-j), u, strict=True):
                v[col(p, (j,))] = x
            yield "fixed", v
        if M and j > M:
            for p in parts(n-j):
                v = [0]*m
                v[col(p, (j,))] = 1
                yield "fixed", v

    if H:
        if c is None:
            # t=M. In free B coordinates b_j=scale[j]*B_j. Since
            # c=t/H is nonintegral, all scale factors are nonzero.
            z = P([0, 1])/H
            d = (z+1)*(z+2)/2
            scale = [1, (z+2)/2, d] + [
                (-1)**(j-2)*z*d*prod(z-k for k in range(1, j-2))/factorial(j-3)
                for j in range(3, 11)]
        for j in range(H+1, n+1):
            for p in parts(n-j):
                v = [0]*m
                for w in parts(j):
                    k = len(w)
                    denom = prod(factorial(x) for x in Counter(w).values())
                    if c is None:
                        # z^j w_j by the multinomial theorem.
                        e = z**(j-k)*prod(1-h*z for h in range(k))
                        v[col(p, w)] = e*prod(scale[a] for a in w)/denom
                    else:
                        v[col(p, w)] = prod(1/c-h for h in range(k))/denom
                yield "J", v

    ker = kernel(n, c)
    yield "Q", ker[(n,)]
    if n >= 8:
        yield "C", ker[{8: (4, 4), 9: (4, 5), 10: (5, 5)}[n]]


def family(H, M, n):
    # First take the quotient by the constant rows over Q.
    m = len(parts(n))
    fixed, other = [[0]*m], []
    for label, v in rows(n, H, M, None):
        if label == "fixed":
            fixed.append(v)
        else:
            other.append((label, v))
    R, k = Mat(fixed).rref()
    lead = [next(j for j in range(m) if R[i, j]) for i in range(k)]
    keep = [j for j in range(m) if j not in lead]
    pivots = {}
    for label, v in other:
        row = [P(v[j])-sum(P(v[p])*R[i, j] for i, p in enumerate(lead))
               for j in keep]
        for pos, u in pivots.items():
            if row[pos]:
                row = [x*u[pos]-y*row[pos] for x, y in zip(row, u, strict=True)]
        if not any(row):
            continue
        pos = min((x.degree(), j) for j, x in enumerate(row) if x)[1]
        # Check before removing the row gcd. This also tests each gcd,
        # since the row gcd divides the chosen pivot.
        for r, _ in row[pos].roots():
            if r.denominator == 1 and r >= 10:
                assert not valid(H or int(r), M or int(r)), (H, M, n, r)
        g = row[pos]
        for x in row:
            g = g.gcd(x)
        pivots[pos] = [x//g for x in row]
        if label != "J":
            yield label, n


def fixed_pair(H, M, n):
    c = Q(M, H)
    matrix = [[0]*len(parts(n))]
    for label, v in rows(n, H, M, c):
        if label in ("Q", "C") and Mat(matrix+[v]).rank() > Mat(matrix).rank():
            yield label, n
        matrix.append(v)
    assert Mat(matrix).rank() == Mat(matrix+list(kernel(n, c).values())).rank()


def check(H, M, method):
    observed = [g for n in range(6, 11) for g in method(H, M, n)]
    # Substitution of 10 only evaluates cutoffs on the constant branch.
    h, m = H or 10, M or 10
    L = min(m+3, h+4+int(h <= 5))
    D = 8 if m == 4 else min(10, h+4)
    want = [("Q", j) for j in range(6, min(10, L)+1)]
    want += [("C", j) for j in range(8, D+1)]
    assert sorted(observed) == sorted(want), (H, M, observed)
    return observed


if __name__ == "__main__":
    for H, M in [(None, 4), (None, 5), (None, 6), (3, None), (4, None), (5, None)]:
        gen = check(H, M, family)
        print(H or "t", M or "t", *(f"{label}{n}" for label, n in gen))
    print("Six families verified over Q[t], no exceptional admissible t >= 10.")
    pairs = [(H, M) for H in range(3, 21) for M in range(4, 21) if valid(H, M)]
    assert len(pairs) == 179
    assert sum(max(h, m) < 10 and (h <= 5 or m <= 6) for h, m in pairs) == 12
    for H, M in pairs:
        check(H, M, fixed_pair)
        kernel.cache_clear()
    print("179 pairs verified over Q in weights 6 to 10, including the 12 fixed pairs.")
