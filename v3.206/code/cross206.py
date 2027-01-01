"""Additional finite tests of Sections 4, 5 and 6.
Uses direct rational ranks and no imports from the main mathematical scripts.
The alternate centered matrices share the node presentation of Section 6.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))

from collections import Counter
from functools import cache
from math import factorial, comb, gcd, prod
from flint import fmpq as Q, fmpz_mat, fmpq_mat, fmpz_mpoly_ctx as RC


def direct_weight_checks():
    """Enumerate nonincreasing gap runs independently and compare (1) and (10)."""
    from itertools import accumulate, combinations_with_replacement

    @cache
    def partitions(weight, cap, low):
        if weight == 0:
            return ((),)
        return tuple((a,) + tail for a in range(low, min(weight, cap) + 1)
                     for tail in partitions(weight - a, a, low))

    def dimensions(gaps, n):
        # Monomials in variables of weights 2,...,m, including 1 at weight zero.
        d = [u for u in range(n + 1) if u not in gaps]
        m = d[1]
        gens = [v for v in d if v > m and
                not any(v - a in d for a in d if 0 < a < v)]
        cols = {p: j for j, p in enumerate(partitions(n, m, 2))}
        quotient, comparison = [], []

        def append_rows(target, polynomial, w):
            if not polynomial:
                return
            for tail in partitions(n - w, m, 2):
                row = [0] * len(cols)
                for p, c in polynomial.items():
                    row[cols[tuple(sorted(p + tail, reverse=True))]] = c
                target.append(row)

        for w in range(2, n + 1):
            h = w // 2
            divisors = {p: prod(factorial(p.count(a)) for a in set(p))
                        for p in partitions(w, m, 2)}
            # (1) uses [z^w](1 + sum u_b z^b)^(v/m) with w > v.
            # Multiply each Laurent relation by h! m^h to clear denominators.
            for v in gens:
                if v >= w:
                    break
                coeff = [factorial(h) * m**(h-t) * prod(v-j*m for j in range(t))
                         for t in range(h + 1)]
                poly = {p: coeff[len(p)] // div for p, div in divisors.items()}
                append_rows(quotient, poly, w)
            # (10) uses [z^w]A^t with w > D_t = d_t for these profiles.
            # The t=1 relations have already removed all variables above m.
            for t in range(2, min(h + 1, len(d))):
                if d[t] >= w:
                    break
                poly = {p: factorial(t) // div for p, div in divisors.items()
                        if len(p) == t}
                append_rows(comparison, poly, w)
        return tuple(len(cols) - fmpz_mat(rows).rank()
                     for rows in (comparison, quotient))

    count = 0
    print("Direct rational dimensions: genus runs weight R C")
    for g in range(1, 15):
        # A nonincreasing sequence of positive gap runs is a partition of g.
        for r in partitions(g, g, 1):
            d = list(accumulate((a + 1 for a in r), initial=0))
            gaps = set(range(d[-1])) - set(d)
            if any(a + b in gaps for a, b in combinations_with_replacement(d, 2)):
                continue
            failure = next(((i, a + b - c) for i, c in enumerate(d)
                            for a, b in combinations_with_replacement(d[i+1:], 2)
                            if a + b - c in gaps), None)
            if failure is None:
                continue
            i, y = failure
            n = d[i] + next(u for u in d if u > y) - 2*i
            R, C = dimensions(gaps, n)
            assert C < R
            print(g, r, n, R, C)
            count += 1
    assert count == 18
    print("Strict weight comparisons", count)


def slots(total, count=4, minimum=0):
    """Generate weakly increasing tuples, one per permutation orbit."""
    if count == 1:
        yield (total,)
    else:
        for a in range(minimum, total // count + 1):
            for rest in slots(total - a, count - 1, a):
                yield (a,) + rest


def solve(p, m, c):
    M = m + p
    tuples = list(slots(4*p))
    index = {t: i for i, t in enumerate(tuples)}
    N = len(tuples)
    multiplicity = {t: 24 // prod(factorial(j) for j in Counter(t).values())
                    for t in tuples}

    # Each row sums over all four slots, including equal entries.
    rows = []
    for sign, minimum in [(1, 0), (-1, 1)]:
        for y in slots(4*p - sign, minimum=minimum):
            row = [0] * N
            for i, v in enumerate(y):
                t = tuple(sorted(y[:i] + (v + sign,) + y[i+1:]))
                row[index[t]] += m + sign * (p - v)
            rows.append(row)
    matrix = fmpz_mat(rows)
    basis, n = matrix.nullspace()
    assert n == p + 1, (n, p)
    K = fmpq_mat([[basis[i, j] for j in range(n)] for i in range(N)])

    def evaluation(w):
        choose = [Q(1)]
        for k in range(1, 4*p + 1):
            choose.append(choose[-1] * (w + 1 - k) / k)
        return [multiplicity[t] * prod(choose[k] for k in t) for t in tuples]

    # Evaluation constraints on the kernel, with normalization last.
    C = fmpq_mat([evaluation(c + j) for j in range(p)]
                 + [[int(t == (p,)*4) for t in tuples]])
    rhs = fmpq_mat([[0]]*p + [[1]])
    q = K * (C * K).solve(rhs)
    assert not any(matrix * q) and C * q == rhs
    for t, i in index.items():
        if max(t) <= 2*p:
            reflected = tuple(2*p - j for j in reversed(t))
            assert q[i, 0] == q[index[reflected], 0]

    def h(w):
        return prod(Q(w-j) * (M-w-j) * (w-c-j) * (M-w-c-j)
                    / ((p-j) * (m-j) * (p-c-j) * (m-c-j)) for j in range(p))

    # Independent of whether the specialized reflection points coincide.
    for w in range(4*p + 1):
        assert sum(b * q[i, 0] for i, b in enumerate(evaluation(Q(w)))) == h(w)
    return {t: q[i, 0] for i, t in enumerate(tuples)}, (len(rows), N, n)


def kernel_checks():
    stages = points = 0
    for end, M, H in [(6, 12, 13), (8, 16, 17), (11, 22, 23), (6, 19, 7)]:
        assert gcd(M, H) == 1 and (M-end-1)*H - 2*M > max(M, H)
        m, c = M - end, Q(M, H)
        previous = {(0,)*4: 1}
        for p in range(1, end + 1):
            current, shape = solve(p, m, c)
            assert all(current[tuple(v + 1 for v in t)] == x
                       for t, x in previous.items())
            previous = current
            stages += 1
            points += 4*p + 1
        print("p M H", end, M, H, "rows columns nullity", *shape)
    assert (stages, points) == (31, 607)
    print("Direct kernel, shift, reflection and evaluation OK", stages, points)


# Raw coefficients and formal division, independent of the node power-sum code.
C=RC.get(('a','b','c','t'))
a,b,c,t=C.gens()
one=C.constant(1)
@cache
def qbin(n,k):
    if k==0 or k==n: return (1,)
    x=list(qbin(n-1,k-1))+[0]*(n-k)
    for i,j in enumerate(qbin(n-1,k)): x[i+k]+=j
    return tuple(x)


def adim(m,h,k):
    f=qbin(m+h,m)
    out=[0]*(k+1)
    for i in range(k+1):
        out[i]=f[i]-sum(out[max(0,i-m-h+1):i])
    return out


def rk(rows):
    if not rows: return 0
    keys=sorted(set().union(*(row.keys() for row in rows)))
    return fmpz_mat([[row.get(k,0) for k in keys] for row in rows]).rank() if keys else 0


def test(m,h,lim,start):
    assert valid(m,h) and lim==4*sum(i//(m-4) for i in range(m))
    # Work in b1, 2 b2, 6 b3, t=v/H. Build U by division truncated to degree three.
    def pprod(rng):
        p=one
        for z in rng: p*=z
        return p
    def cut(F):
        return C.from_dict({k:v for k,v in F.to_dict().items() if k[-1]<=m-3})
    val=[one,a,b,c]
    U=[sum(comb(r,j)*val[j]*pprod(t*(m+i*h) for i in range(r-j)) for j in range(r+1)) for r in range(4)]
    B=[cut(sum(comb(r,j)*U[j]*pprod(t*(i*h-m) for i in range(r-j)) for j in range(min(r,3)+1))) for r in range(lim+1)]
    assert B[:4]==val and all(not B[j] for j in range(m+1,lim+1))
    # m^n n! times [x^n] b(x)^(H/M) via m b dR = h R db
    R=[one]
    for n in range(1,lim+1):
        R.append(cut(sum((h*comb(n-1,j-1)-m*comb(n-1,j))*m**(j-1)*B[j]*R[n-j] for j in range(1,n+1))))
    # Center b through degree m. No use of the Newton sums or an H cutoff.
    Z=[cut(sum(comb(m-j,r-j)*factorial(r)//factorial(j)*(-a)**(r-j)*m**j*B[j] for j in range(r+1))) for r in range(min(m,lim)+1)]
    assert not Z[1]
    @cache
    def gen(w,j,center):
        if w==0:return (one,)
        V=Z if center else B
        return tuple(cut(V[i]*p) for i in range(j,min(m,w)+1) for p in gen(w-i,i,center))
    dims=adim(m,h,lim)
    for w in range(start,lim+1):
        T=[cut(R[j]*f).to_dict() for j in range(h+1,w+1) for f in gen(w-j,1,False)]
        Z0=[f.to_dict() for f in gen(w,2,True)]
        # Take both ranks directly, without the formula for the tail dimension.
        k=rk(T+Z0)-rk(T)
        assert k==dims[w]-(w==lim),(m,h,w,k,dims[w])
    gen.cache_clear()


def valid(m,h):
    return gcd(m,h)==1 and m*h>max(3*m+4*h,2*m+5*h)


def matrix_checks():
    n=w=0
    for h in range(4,25):
        for m in range(6,25):
            b=4*sum(i//(m-4) for i in range(m))
            if valid(m,h) and max(m,h)<b:
                test(m,h,b,0)
                n+=1
                w+=b+1
    assert (n,w)==(64,1164)
    print('Alternate matrices, finite cases and weights',n,w,flush=True)
    for m in range(6,16):
        b=4*sum(i//(m-4) for i in range(m))
        h=next(h for h in range(b,200) if valid(m,h))
        test(m,h,b,b-2)
        n+=1
        w+=3
    for h in range(4,16):
        m=next(m for m in range(16,200) if valid(m,h))
        test(m,h,16,14)
        n+=1
        w+=3
    for m,h in [(16,17),(17,16),(23,19),(24,17),(25,16),(50,19),(100,17)]:
        test(m,h,16,14)
        n+=1
        w+=3
    assert (n,w)==(93,1251)
    print('Including strip and quadrant samples, cases and weights',n,w)


if __name__ == "__main__":
    direct_weight_checks()
    kernel_checks()
    matrix_checks()
