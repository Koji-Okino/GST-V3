"""Cross-check the mixed enumeration, 79 rational ranks and all search groups.

The rank tests work directly in the original weighted polynomial ring.
The group counts use the same mathematical filters as the paper. They
test neither dependence nor independence of any surviving triple.
"""
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))

from collections import Counter
from hashlib import sha256
from math import comb, factorial, gcd
from flint import fmpz_mat

logs = here.parent / "results"


def mixed():
    # Enumerate q by distance from the Frobenius number. The least
    # nonnegative solution of jm = r (mod e) is unique since r < em.
    cases = []
    for e in range(7, 81):
        for m in range(e + 1, 81 - e):
            if gcd(e, m) != 1:
                continue
            inv = pow(m, -1, e)
            frob = e*m - e - m
            for q in range(max(m + 1, frob - 80), frob):
                if q >= (q*inv % e)*m:  # q is representable
                    continue
                r = frob - q
                j = (r*inv) % e
                i, rem = divmod(r - j*m, e)
                assert rem == 0
                k = (i + 1)*(j + 1)
                if min(i, j) > 0 and k >= 6:
                    cases.append((e, m, q, i, j, r, min(k, e - 1)))
    entries = (logs / "sweep191.log").read_text(encoding="ascii").splitlines()
    assert cases == sorted(tuple(map(int, line.split()[:7])) for line in entries)
    counts = Counter(row[-1] for row in cases)
    assert len(cases) == 1589
    print("Gap enumeration", len(cases), "by final index", *sorted(counts.items()))
    return cases


def rational_ranks(e, m, q, h):
    n = q + h
    # Encode monomials as mixed-radix integers. Within weight n each
    # exponent of x_j is at most n//j, so products use ordinary addition.
    basis = [[] for _ in range(n + 1)]
    basis[0] = [0]
    step = {}
    stride = 1
    for j in range(2, e + 1):
        step[j] = stride
        for t in range(j, n + 1):
            basis[t].extend(x + stride for x in basis[t - j])
        stride *= n//j + 1
    index = {x: col for col, x in enumerate(basis[n])}
    assert len(index) == len(basis[n])

    def multiples(u, end):
        # E = 1 + sum x_j z^j. Apply e E (E^(u/e))' = u E' E^(u/e)
        # to get P_t = e^t t! [z^t] E^(u/e), an integral polynomial.
        polys = [{0: 1}]
        for t in range(1, end + 1):
            p = {}
            for j in range(2, min(t, e) + 1):
                c = ((u + e)*j - e*t) * e**(j - 1)
                c *= factorial(t - 1) // factorial(t - j)
                for x, v in polys[t - j].items():
                    y = x + step[j]
                    p[y] = p.get(y, 0) + c*v
            polys.append(p)
            if t <= u:
                continue
            # Remove content for these rows only, retaining P_t above.
            common = gcd(*p.values()) or 1
            for x in basis[n - t]:
                row = [0]*len(index)
                for y, v in p.items():
                    row[index[x + y]] = v // common
                yield row

    rows = list(multiples(m, min(n, m + e - 1)))
    rows.extend(multiples(q, n))  # last row is C_h(q) up to a nonzero scalar
    before = fmpz_mat(rows[:-1]).rank()
    after = fmpz_mat(rows).rank()
    assert after == before + 1, (e, m, q, h, before, after)
    return len(index), before, after


def small(cases):
    values = []
    for e, m, q, i, j, r, h in cases:
        if q + h <= 28:
            values.append((e, m, q, h, *rational_ranks(e, m, q, h)))
    assert len(values) == 79
    # Digest of ASCII rows e m q h ambient rank_before rank_after with LF.
    raw = "".join(" ".join(map(str, row)) + "\n" for row in values)
    print("Original quotient over Q, rank increases", len(values), "of 79")
    print("Rank table SHA-256", sha256(raw.encode("ascii")).hexdigest())
    return raw


def divisors(e):
    # Squarefree divisors with their inclusion-exclusion signs.
    terms = [(1, 1)]
    a = e
    for p in range(2, e + 1):
        if a % p == 0:
            terms += [(p*d, -sign) for d, sign in terms]
            while a % p == 0:
                a //= p
    return terms


def group_counts():
    groups = {}
    q_max = k_max = 0
    for e in range(7, 203):
        terms = divisors(e)
        # If m<120 both i and j are <118. Otherwise k<120 and j<7.
        bound = 6 if e >= 120 else 117
        for j in range(1, min(bound, e - 3) + 1):
            for i in range(1, bound + 1):
                k = (i + 1)*(j + 1)
                base = 5 + 2*comb(i + j + 1, 2)
                if k < 6 or e >= base + 2*comb(min(i, j) + 1, 2):
                    continue
                # Inclusive upper endpoint. Test the two retained groups
                # and the weighted assignment bound independently.
                hi = 119 if k >= 120 or j >= 7 else 28804
                if hi <= e or (e - j - 2)*hi <= (i + 1)*e:
                    continue
                for size, b in ((i, 4*i), (j, 2*i)):
                    if e - b >= max(j, 5):
                        hi = min(hi, base + size*(size + 1) - 1)
                s = i + 1
                weight = 2*i + j*s*(2*s - 1) + j*(j - 1)*((s*s + 1)//2)
                hi = min(hi, 4 + weight)

                def eligible(m):
                    r = i*e + j*m
                    q = e*m - e - m - r
                    return (r > 80 and q > m and
                            (q + 6 > 2*e or 2*(q + 6) > 3*m))

                if hi <= e or not eligible(hi):
                    continue
                # All lower tests are monotone in m since e >= j+3.
                # Search for the first eligible m before testing coprimality.
                left, right = e + 1, hi
                while left < right:
                    mid = (left + right)//2
                    if eligible(mid):
                        right = mid
                    else:
                        left = mid + 1
                count = sum(sign*(hi//d - (left - 1)//d) for d, sign in terms)
                if not count:
                    continue
                m = next(v for v in range(hi, left - 1, -1) if gcd(v, e) == 1)
                r = i*e + j*m
                q_max = max(q_max, e*m - e - m - r)
                k_max = max(k_max, k)
                total, _, old_m, old_r = groups.get((i, j), (0, 0, 0, 0))
                groups[i, j] = (total + count, e, max(old_m, m), max(old_r, r))

    data = (logs / "box191.log").read_text(encoding="ascii").splitlines()
    table = [(i, j, *groups[i, j]) for i, j in sorted(groups)]
    assert data[0] == "i j count e_max m_max r_max"
    assert table == [tuple(map(int, row.split())) for row in data[1:-1]]
    total = sum(row[2] for row in table)
    i, j, _, e, m, r = map(max, zip(*table))
    maxima = (e, m, q_max, r, i, j, k_max)
    assert data[-1] == "total %d maxima e m q r i j k " % total + " ".join(map(str, maxima))
    assert (len(table), total) == (6500, 23928886)
    print("Inclusion-exclusion", len(table), "groups", total, "triples, all rows and maxima OK")


if __name__ == "__main__":
    raw = small(mixed())
    group_counts()
    print("e m q h_final ambient rank_before rank_after")
    print(raw, end="")
