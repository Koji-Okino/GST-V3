"""Direct block assignments and recovery by leading terms, (7) through (12)."""
from collections import Counter
from itertools import combinations, product
from math import factorial, gcd, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as Q, fmpq_poly as Poly

X = Poly([0, 1])


def choose(z, n):
    return prod((z - i for i in range(n)), start=Q(1)) / factorial(n)


def recover(j, d, powers):
    # Newton recursion on the normalized residual moments.
    c = [Q(1)]
    for t in range(1, 2*j + 2):
        c.append(-sum(c[t-k]*powers[k] for k in range(1, t+1))/t)
    # Hold c_1,...,c_j fixed. Reconstruct the second factor of (11)
    # by truncating E(z)(1-Xz)^(-d), then multiply back.
    pi = [sum(c[t-k]*choose(-d, k)*(-X)**k for k in range(t+1))
          for t in range(j+1)]
    delta = sum(pi[k]*X**(j-k) for k in range(j+1))
    assert delta[j] == choose(d+j, j) != 0
    basis = {}
    for r in range(j+1):
        t = j+1+r
        f = sum(pi[k]*choose(d, t-k)*(-X)**(t-k) for k in range(j+1))
        assert f.derivative() == -d*(-1)**r*choose(d-1, r)*delta*X**r
        assert f.degree() == t
        basis[t] = f, c[t]
    # Each basis polynomial has a known value at b_0. Reduce a target
    # polynomial to a constant without using b_0 itself in the reduction.
    out = []
    for r in range(4):
        f = delta**2 * X**r
        v = Q(0)
        while f.degree() > j:
            k = f.degree()
            if k not in basis:
                a, b = k-j-1, j+1
                basis[k] = basis[a][0]*basis[b][0], basis[a][1]*basis[b][1]
            g, val = basis[k]
            ratio = f[k]/g[k]
            f -= ratio*g
            v += ratio*val
        assert f.degree() <= 0
        out.append(v+f[0])
    return out


def direct(e, m, i, j, shift):
    tau = Q(m, e)
    eta = m-i-tau*j
    d = (eta-i)/(tau-i)
    u = [m*t for t in range(1, i+1)]
    v = [-e*(shift+t) for t in range(j)]
    raw = u + v + [0]
    weights = [Q(1)]*i + [tau]*j + [eta]
    mean = sum(z*w for z, w in zip(raw, weights))/m
    z = [a-mean for a in raw]
    assert sum(w*a for a, w in zip(z, weights)) == 0
    # Enumerate unordered slots per block. Each ordering has equal weight.
    blocks = list(combinations(range(len(z)), j+2))
    def square(group):
        return prod((z[a]-z[b])**2 for a, b in combinations(group, 2))
    factors = {group: factorial(j+2)*square(group) for group in blocks}
    total = [Q(0)]*4
    survivors = 0
    for slot in product(blocks, repeat=i):
        used = Counter(t for group in slot for t in group)
        coeff = prod(weights[t]-r for t, c in used.items() for r in range(c))
        if not coeff:
            continue
        survivors += 1
        assert all(sum(t < i for t in group) == 1 for group in slot)
        coeff *= prod(factors[group] for group in slot)
        moments = [sum((w-used[t])*z[t]**r for t, w in enumerate(weights))/(tau-i)
                   for r in range(2*j+2)]
        for r, val in enumerate(recover(j, d, moments)):
            total[r] += coeff*val
    assert survivors == factorial(i)
    D = square(range(i, len(z)))**i * prod((a-b)**2 for a in u for b in v+[0])
    D *= prod(b*b for b in v)
    fall = lambda alpha: factorial(i)*choose(alpha, i)
    factor = factorial(i)*factorial(j+2)**i * fall(eta)*fall(tau)**j
    assert total == [factor*D*(-mean)**r for r in range(4)]
    assert all(total)
    return int(d < 0)


def ranges():
    # Start from i and scan all j until the monotone cost exceeds the budget.
    count = 0
    for m in range(5, 151):
        for i in range(1, m//6+1):
            for j in range(1, 59):
                if (j+2)*(i+1)*(j+1) - j*(j+1) - 2 >= m:
                    break
                for e in range(j+3, min(60, m-1)+1):
                    if gcd(m, e) != 1 or (e-j-2)*m <= (i+1)*e:
                        continue
                    tau = Q(m, e)
                    d = (m-2*i-j*tau)/(tau-i)
                    assert d.denominator != 1 or abs(d) > j
                    count += 1
    assert count == 119684
    print("Residual weight checks", count)


if __name__ == "__main__":
    cases = [(7, 19, 1, 1), (11, 29, 1, 2), (13, 43, 1, 3),
             (7, 31, 2, 1), (37, 41, 2, 1), (37, 43, 2, 2),
             (11, 37, 2, 2), (8, 21, 3, 1), (5, 21, 3, 1)]
    assert sum(direct(*v, h) for h, v in enumerate(cases, 7)) == 3
    print("Direct block assignments and leading-term recovery: 36 identities in 9 samples.")
    ranges()
