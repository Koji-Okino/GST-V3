"""Numerical checks of H_N = C_N - X_N. Print CSV to standard output.

Run with Python 3.11+ and mpmath 1.3.0 on Linux or WSL. The two runs use
different precisions and quadrature orders. Optional --check compares the
computed values with finite.csv after both numerical runs have finished.
"""
import argparse
import csv
import resource
import sys
from fractions import Fraction
from math import comb

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
cap = min(v for v in (soft, hard, 27_500_000_000) if v >= 0)
resource.setrlimit(resource.RLIMIT_AS, (cap, hard))
if not __debug__:
    raise SystemExit("Enable assertions")

from mpmath import mp
from mpmath.libmp import to_rational

ORDERS = (*range(1, 17), 20, 24, 32, 64)


def coefficient(k):
    """c_k from the moment formula of GST v3.53, Section 1."""
    b = [mp.mpf(comb(2*j, j)) / 4**j for j in range(k)]
    h = [(2*j + 1)*b[j] for j in range(k)]
    total = mp.altzeta(k+2)*h[k-1]
    for j in range(1, k):
        moment = mp.fsum(mp.mpf(comb(j, i)*2**(j-i)) / (j+i)**(k+2)
                         for i in range(j+1))
        total += (-1)**j * b[j] * h[k-1-j] * moment
    return mp.factorial(k-1)*total


def quadrature(order):
    """Gauss-Legendre rule on three panels. The weights include a factor 2."""
    nodes, weights = mp.gauss_quadrature(order, "legendre")
    panels = list(map(mp.mpf, ("0", "0.8", "0.96", "1")))
    for lo, hi in zip(panels, panels[1:]):
        for node, weight in zip(nodes, weights):
            u = lo + (node+1)*(hi-lo)/2
            yield u, (1-u)/2, 1-u*u, weight*(hi-lo)


def transition(x, grid):
    """F and F' from the inverse integral of GST v3.54, equation (1)."""
    integral = derivative = 0
    for u, b, v, w in grid:
        p = 1/(1+mp.exp(x*v))
        a = p*u
        y = 2*b / (1-a+mp.sqrt((1-a)**2+4*a*b))
        # y = b + a*y*(1-y). The logarithmic primitive is the integral
        # of y with respect to a, from 0 to the displayed a.
        integral += w*(a*y - b*mp.log1p(-a*(1-y)) - (1-b)*mp.log1p(a*y))
        derivative -= w*y*v*a*(1-p)
    f = 4*x*integral + 2*mp.log1p(mp.exp(-x))
    df = 4*(integral+x*derivative) - 2/(1+mp.exp(x))
    return f, df


def run(digits, order):
    mp.dps = digits
    grid = list(quadrature(order))
    c = [0] + [coefficient(k) for k in range(1, max(ORDERS)+3)]
    tol = mp.mpf("1e-26")

    def G(n, x):
        f, df = transition(x, grid)
        y = 1/x
        scale = c[n+1]*y**(n+1)
        g = (f - mp.polyval(c[n::-1], y))/scale
        dp = -y*mp.polyval([k*c[k] for k in range(n, -1, -1)], y)
        return g, (df-dp)/scale + (n+1)*g*y

    def match(n):
        x = n - mp.mpf(1)/6
        for _ in range(15):
            g, dg = G(n, x)
            assert x > 0 and dg > 0
            if abs(g) < tol:
                return x, dg
            x -= g/dg
        raise ArithmeticError(("match", n))

    indices = set(ORDERS) | {n+1 for n in ORDERS}
    points = {n: match(n) for n in sorted(indices)}
    for n in ORDERS:
        z, dz = points[n]
        right, dr = points[n+1]
        gap = right-z
        left_slope = gap - 1/dz
        # G_n - 1 = (T_{n+2}/T_{n+1}) G_{n+1}.
        right_slope = gap - right*c[n+1]/(c[n+2]*dr)
        assert gap > 0 and right_slope < 0
        assert (left_slope < 0) == (n == 2 or n >= 9)
        row = [z, right, left_slope, right_slope]
        if left_slope < 0:
            # Divide out both endpoint zeros before the secant iteration.
            def residual(t):
                g, _ = G(n, z+t*gap)
                return (g-t)/(t*(1-t))

            t0 = mp.mpf("0.05")/n
            tau = mp.findroot(residual, (t0, 2*t0), tol=tol)
            assert 0 < tau < 1 and abs(residual(tau)) < mp.mpf("1e-23")
            row.extend((tau, n*tau))
        yield row


def compare(path, rows):
    """Compare stored mpf values and printed decimals as exact rationals."""
    with open(path, encoding="utf-8", newline="") as fp:
        boxes = {int(row["N"]): row for row in csv.DictReader(fp)}
    assert set(boxes) == set(range(1, 50))
    keys = ("z_left_floor13", "z_right_floor13", "Hprime0_floor10",
            "Hprime1_floor10", "tau_floor11")
    labels = ("z_N", "z_next", "Hprime_0", "Hprime_1", "tau_N")
    hits = []
    count = 0
    for n, values in zip(ORDERS, rows, strict=True):
        if n == 64:
            continue
        box = boxes[n]
        assert (box[keys[-1]] == "NA") == (len(values) == 4)
        for label, key, value in zip(labels, keys, values[:5]):
            digits = int(key.split("floor")[-1])
            lo = Fraction(box[key])
            hi = lo + Fraction(1, 10**digits)
            raw = Fraction(*to_rational(value._mpf_))
            assert lo < raw < hi, (n, label, lo, raw, hi)
            count += 1
            shown = Fraction(mp.nstr(value, 16))
            assert lo <= shown <= hi, (n, label, shown)
            if shown in (lo, hi):
                side = "lower" if shown == lo else "upper"
                hits.append((n, label, side))
    assert count == 88
    assert hits == [(7, "z_next", "upper"), (8, "z_N", "upper"),
                    (11, "z_next", "lower"), (12, "z_N", "lower"),
                    (20, "z_N", "lower")]
    print("Empirical estimates against certified decimal intervals", file=sys.stderr)
    print("Before formatting (78 digits), strictly inside:", count, "of", count,
          file=sys.stderr)
    print("At 16 significant digits, strictly inside:", count-len(hits), "of",
          count, file=sys.stderr)
    print("At 16 significant digits, equal to a bound:", len(hits), file=sys.stderr)
    print("N field bound", file=sys.stderr)
    for hit in hits:
        print(*hit, file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", metavar="CSV", help="check against finite.csv")
    args = parser.parse_args()
    low = list(run(64, 80))
    high = list(run(78, 104))
    if args.check:
        compare(args.check, high)
    print("N,z_N,z_next,Hprime_0,Hprime_1,tau_N,N_tau_N")
    for n, a, b in zip(ORDERS, low, high, strict=True):
        assert len(a) == len(b)
        assert max(abs(x-y) for x, y in zip(a, b)) < mp.mpf("1e-20")
        fields = [mp.nstr(x, 16) for x in b]
        if len(fields) == 4:
            fields.extend(("NA", "NA"))
        print(n, *fields, sep=",")


if __name__ == "__main__":
    main()
