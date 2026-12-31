"""Exact jet check of (4) and (16), without symbolic differentiation.

Run from the distribution as python code/jet_direct.py. Only the standard
library is required. The auxiliary variable t has index 48. The three blocks
0..15, 16..31, 32..47 respectively denote the coordinates of the base
point, first coefficient and second coefficient. A monomial is an ordered
tuple of variable indices, with repetitions for powers.
"""
if __name__ == "__main__":
    import limit
from collections import defaultdict
from itertools import combinations


class Poly(dict):
    def __add__(self, other):
        result = self.copy()
        for m, c in other.items():
            result[m] = result.get(m, 0) + c
            if result[m] == 0:
                del result[m]
        return Poly(result)

    def __sub__(self, other):
        return self + Poly((m, -c) for m, c in other.items())

    def __mul__(self, other):
        result = defaultdict(int)
        for m, c in self.items():
            order = sum(i // 16 for i in m if i < 48)
            for n, d in other.items():
                if order + sum(i // 16 for i in n if i < 48) <= 2:
                    result[tuple(sorted(m + n))] += c * d
        return Poly((m,c) for m,c in result.items() if c)

    def coeff(self, k):
        return Poly((m[:-k] if k else m, c)
                    for m, c in self.items() if m.count(48) == k)

    def degree(self):
        return max((m.count(48) for m in self), default=-1)

    def at_one(self):
        return sum((self.coeff(i) for i in range(self.degree()+1)), Poly())

    def remainder(self, divisor):
        assert divisor.degree() == 2 and divisor.coeff(2) == {(): 1}
        r = self
        for k in range(r.degree(), 1, -1):
            r = r - r.coeff(k) * Poly({(48,) * (k-2): 1}) * divisor
        assert r.degree() < 2
        return [r.coeff(0), r.coeff(1)]


def equations(jets):
    # Substitute x + s v + s^2 w at the factor level, before any
    # multiplication, evaluation or remainder in (4). Work modulo s^3.
    t, one = Poly({(48,): 1}), Poly({(): 1})
    variables = [Poly({(i+16*k,): 1 for k in range(3 if jets else 1)})
                 for i in range(16)]
    a,b,f,f0,h,h0,i,i0,j,j0,l,l0,n,n0,o,o0 = variables
    A,B,G,K = t-a, t-b, t, t-one
    F,H,I,J,L,N,O = [t*t + t*u + v for u,v in zip(variables[2::2], variables[3::2])]
    E = H*K*N - G*J*O - (h-j-one+n-o)*I*L
    assert E.degree() == 3
    P = A*I*O + B*L*N
    rows = [E.coeff(k) for k in range(4)]
    rows.extend([(A*F-J*L).coeff(0), (B*F+H*I).at_one(), P.coeff(0), P.at_one()])
    for p, divisor in [(A*I*O-B*L*N, F), (J*L-A*F*K, I), (H*I-B*F*G, L),
                       (H*I+B*F*G, N), (J*L+A*F*K, O)]:
        rows.extend(p.remainder(divisor))
    assert len(rows) == 18 and all(rows)
    return rows


def derivatives(row):
    # Replacing one occurrence gives J v or J w. Unordered pairs of
    # distinct occurrences give (v^T Hess v)/2, including diagonal terms.
    result = defaultdict(int)
    for m, c in row.items():
        assert all(0 <= i < 16 for i in m)
        result[m] += c
        for pos, i in enumerate(m):
            rest = m[:pos] + m[pos+1:]
            result[rest + (i+16,)] += c
            result[rest + (i+32,)] += c
        for a,b in combinations(range(len(m)), 2):
            rest = m[:a] + m[a+1:b] + m[b+1:]
            result[rest + (m[a]+16, m[b]+16)] += c
    return Poly((m,c) for m,c in result.items() if c)


def main():
    base, direct = equations(False), equations(True)
    assert {i for p in direct for m in p for i in m} == set(range(48))
    counts = [0,0,0]
    for k, (row, jet) in enumerate(zip(base, direct), 1):
        assert derivatives(row) == jet, k
        for m in jet:
            counts[sum(i//16 for i in m)] += 1
    print('18/18 rows of (4), 48 symbols, exact equality through order two in (16).')
    print('Nonzero monomials summed over rows at orders 0, 1, 2:', *counts)


if __name__ == '__main__':
    main()
