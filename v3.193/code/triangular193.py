"""Recheck (34), (39) and (40) by triangular evaluation of (31)."""

from math import factorial, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_mpoly_ctx

H, I, c = fmpz_mpoly_ctx.get(("H", "I", "c")).gens()


def rise(x, n):
    return prod(x + j for j in range(n))


def direct(n, p):
    """Return 2^(2n-1) T using evaluations instead of the transitions (35)."""
    a = H - n
    weights = []
    total = 0
    for t in range(n + 1):
        # Evaluate F at d+t. Divide the row by (a+2t)_(n-t)
        # and scale by 2^(n-1) (a)_(n+t). The diagonal becomes t!
        # when the unknowns are w_j = 2^(n-1) (a)_(n+j) v_j.
        value = (a + 2*t + 1) * rise(a, 2*t)
        value *= prod(a + 2*(t+c+2-p+b) for b in range(n-1))
        for j, w in enumerate(weights):
            value -= w * rise(t-j+1, j) * rise(a+n+t, t-j) * rise(a+n+j, t-j)
        w, rem = divmod(value, factorial(t))
        assert not rem
        weights.append(w)
        total += w * rise(c+H+I+1, t) * rise(2*c+2-p+t, n-t) * rise(H+t+1, n-t)
    scaled, rem = divmod(total, (a+1)*(a+2*n-1))
    assert not rem
    return scaled


def verify():
    transition = run_path(str(Path(__file__).resolve().with_name("mixed193.py")))["scalar"]
    tests = terms = polynomials = 0
    for n in list(range(2, 9)) + list(range(9, 26, 2)):
        A = prod(range(1, 2*n-2, 2))
        lead = A * 2**(2*n-1)
        powers = {}
        if n % 2:
            for ell in range(3, 2*n-2, 2):
                if any(ell % j == 0 for j in range(2, ell)):
                    continue
                w = 0
                while A % ell**(w+1) == 0:
                    w += 1
                if w >= 2:
                    powers[ell] = w
        tests += len(powers)
        for p in (n, n-1):
            poly = direct(n, p)
            data = poly.to_dict()
            # The direct solve above does not depend on the transition output.
            assert data == transition(n, p).to_dict()
            polynomials += 1
            terms += len(data)
            assert poly.degrees()[2] == 2*n-1
            second = -(H**2 + 2*H*I + H*p - n*n + 3*n*p - 2*n - 2*p + 2)
            rest = poly - lead*c**(2*n-1) - second*(lead//2)*c**(2*n-2)
            assert rest.degrees()[2] <= 2*n-3
            for (r, _, k), val in data.items():
                if k == 2*n-1:
                    continue
                for ell, w in powers.items():
                    assert val * ell**(r+2*n-1-k) % ell**(w+1) == 0
    assert (polynomials, terms, tests) == (32, 222564, 33)
    print("Triangular evaluation confirmed 32 polynomials, 222564 terms and 33 valuation tests.")


if __name__ == "__main__":
    verify()
