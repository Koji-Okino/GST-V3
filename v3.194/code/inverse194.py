"""Check all 30 mixed polynomials via (39) without the transitions (53).

This comparison shares the scalar formula, precision and FLINT integer
arithmetic with mixed_bound.py. Run next to that file and limit.py.
"""

from math import factorial, prod
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
from flint import fmpz_mpoly_ctx

z, X, i = fmpz_mpoly_ctx.get(("z", "X", "i")).gens()


def inverse(n, p, w):
    """Triangular evaluation followed by an explicit inverse.

    Write D_l = F(d+l) / (l! (a+2l)_(n-l)), using rising factorials.
    By evaluation in (39), D_l = sum_j binom(H+2l-j-1,l-j) v_j.
    Its inverse has entries (-1)^(l-j) (H+l)/(H+j) binom(H+j,l-j).
    Indeed, for s = l-j the product entry equals
       [t^s] (1-t)^(-H-l) (1-2t) (1-t)^(H+j-1)
     = [t^s] (1-2t) (1-t)^(-s-1)
    which is 1 for s=0 and 0 for s>0. All binomials are polynomial.
    """
    H = z * X
    a = H - n
    b = 2 - p
    fac = factorial(n)
    modulus = z ** (w + 1)

    # S_l = n! (2z)^(n-1) (a)_(2n+1) v_l / (H+l).
    # The rising factors indexed 2j through n+j cancel in the jth
    # contribution. The factor n! clears j! (l-j)! in that summand.
    S = [0] * (n + 1)
    for j in range(n + 1):
        h = (a + 2*j + 1) * prod(a+r for r in range(2*j))
        h *= prod(H+r for r in range(j+1, n+1))
        for r in range(n - 1):
            h = (h * (2 + z*(a + 2*j + 2*b + 2*r))) % modulus
        for l in range(j, n+1):
            S[l] += h * (fac // (factorial(j)*factorial(l-j)))
            h = (h * (l - 2*j - H)) % modulus

    # Assemble (39) in increasing l. B and C here include one z each.
    B, C = 2 + z*b, 1 + z*(H + i + 1)
    left = [1]
    for l in range(n):
        left.append((left[-1] * (C + z*l)) % modulus)
    rhs = 0
    for l in range(n+1):
        rhs = (rhs * (B + (l-1)*z) + S[l] * left[l]) % modulus

    # Invert H^2 - (n-1)^2 by a finite geometric series.
    k, delta = w//2, (n-1)**2
    inv = -sum(H**(2*r) * delta**(k-r) for r in range(k+1))
    num = (rhs * inv) % modulus
    den = delta**(k+1) * fac
    assert not any(int(v) % den for v in num.to_dict().values())
    return {abc: int(v)//den for abc, v in num.to_dict().items()}


def main():
    coefficients = run_path(str(here / "mixed_bound.py"))["coefficients"]
    total = 0
    for n in range(27, 56, 2):
        # The number of odd multiples at each prime power is largest
        # at prime 3. Therefore W_* is exactly the 3-adic order of A.
        A = prod(range(1, 2*n-2, 2))
        w = 0
        while A % 3 == 0:
            w += 1
            A //= 3
        for p in (n, n-1):
            ans = inverse(n, p, w)
            assert ans == coefficients(n, p, w), (n, p)
            print(n, p, w, len(ans), flush=True)
            total += len(ans)
    assert total == 46548
    print(total)


if __name__ == "__main__":
    main()
