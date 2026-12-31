"""Direct evaluations of the two large p-resultants, independent of their PRS."""
import limit
from math import prod
from flint import fmpz, nmod_poly
from deriv152 import derive


def check(D, A1, A2, prime):
    assert fmpz(prime).is_prime()

    def reduce_poly(G):
        n, s, m, x = map(int, G.degrees())
        assert not s and not x
        rows = [[0]*(n+1) for _ in range(m+1)]
        for (i, _, j, _), c in G.terms():
            rows[j][i] = (int(c.numerator)*pow(int(c.denominator), -1, prime)) % prime
        R = [nmod_poly(row, prime) for row in rows]
        assert R[-1] and max(v.degree() for v in R) == n
        return R

    def specialize(rows, t):
        z = nmod_poly([int(row(t)) for row in rows], prime)
        assert z.degree() == len(rows)-1
        return z

    def interpolate(values, start):
        # Lagrange products for start,...,start+n.
        n = len(values)-1
        assert 0 <= start <= start+n < prime
        fact = [1]
        for i in range(1, n+1):
            fact.append(i*fact[-1] % prime)

        def tree(i, j):
            if j-i == 1:
                den = (-1)**(n-i)*fact[i]*fact[n-i]
                v = values[i]*pow(den, -1, prime) % prime
                return nmod_poly([v], prime), nmod_poly([-start-i, 1], prime)
            m = (i+j)//2
            a, b = tree(i, m)
            c, d = tree(m, j)
            return a*d+b*c, b*d

        result = tree(0, n+1)[0]
        assert result.degree() <= n
        assert all(int(result(start+i)) == v for i, v in enumerate(values))
        return result

    M = reduce_poly(D)
    results = []
    for A, expected in [(A1, 2469), (A2, 2521)]:
        N = reduce_poly(A)
        bound = max(g.degree() for g in M)*(len(N)-1)
        bound += max(g.degree() for g in N)*(len(M)-1)
        assert bound == expected
        start = 9
        values = [int(specialize(M, t).resultant(specialize(N, t)))
                  for t in range(start, start+bound+1)]
        results.append(interpolate(values, start))
    P, Q = results
    gcd = P.gcd(Q)
    assert (P.degree(), Q.degree(), gcd.degree()) == (2389, 2447, 1030)

    r = nmod_poly([0, 1], prime)
    factors = (r, r-1, r+1, r-3, 3*r-1, r**2-r+1, 3*r**2-2*r+3,
               r**2+1, 5*r**2-6*r+5, 5*r**2-2*r+1, r**2-r+2, 2*r**2-r+1,
               13*r**4-16*r**3+26*r**2-8*r+1, 19*r**4-36*r**3+82*r**2-36*r+19)
    powers = (41, 126, 249, 34, 46, 189, 27, 16, 16, 6, 3, 2, 2, 2)
    target = prod(g**e for g, e in zip(factors, powers, strict=True))
    assert target.degree() == 1030
    assert gcd*int(target.leading_coefficient()) == target
    print("Modulo", prime, "2470 and 2522 evaluations verified. Degrees 2389, 2447. Gcd 1030 with prescribed factors.")


if __name__ == "__main__":
    A1, A2, _, D, *_ = derive()
    for modulus in (1000000007, 998244353):
        check(D, A1, A2, modulus)
