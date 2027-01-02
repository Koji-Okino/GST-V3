"""Small exact check for a first-order rank drop at two equal masses."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py").resolve()))
from math import comb, prod
from flint import fmpz_mat


def parts(n, low=2):
    if n == 0:
        yield ()
    for j in range(low, n + 1):
        for tail in parts(n - j, j):
            yield (j,) + tail


def addpoly(dest, poly, shift, const):
    for mon, value in poly.items():
        m = tuple(i + j for i, j in zip(mon, shift))
        dest[m] = dest.get(m, 0) + const * value


def mul(f, g):
    result = {}
    for shift, coeff in g.items():
        addpoly(result, f, shift, coeff)
    return result


def cluster(p, H, k):
    # We omit d by homogeneity, retaining v,E_2,...,E_p.
    zero = (0,) * p
    inner = [{zero: p}]
    P, dp = [None], [None]
    for j in range(1, k + 1):
        # Newton sums of p centered unit nodes.
        L = {}
        for i in range(2, min(j, p) + 1):
            shift = tuple(int(h == i) for h in range(1, p + 1))
            if i == j:
                L[shift] = -j
            else:
                addpoly(L, inner[j - i], shift, -1)
        inner.append(L)
        # Scale each P_j by (2H)^j. Both cluster centers become +/-H.
        m = {}
        for n in range(j + 1):
            b = comb(j, n)
            addpoly(m, inner[n], zero, b * H**(j-n) * (2*H)**n)
            pair = 2*(H-2)**n + (H-2)*(-2)**n
            assert pair % H == 0
            if pair:
                power = (n,) + zero[1:]
                m[power] = m.get(power, 0) + b*(-H)**(j-n)*p*2**n*(pair//H)
        P.append({mon: val for mon, val in m.items() if val})
        # d/d(mu) at d=1,v=E_i=0. Both centers have derivative 1/(4p).
        dp.append((-H)**j + (j*H**j if j % 2 else 0))
    assert P[1] == {} and dp[1] == 0
    products = list(parts(k))
    phi = sum(q.count(3)//2 + sum(i>=4 for i in q) <= p for q in products)
    polynomials, derivative = [], []
    for q in products:
        row = {zero: 1}
        for j in q:
            row = mul(row, P[j])
        polynomials.append(row)
        derivative.append(sum(dp[j]*prod(P[i].get(zero,0)
                              for i in q[:t]+q[t+1:]) for t,j in enumerate(q)))
    mons = sorted(set().union(*polynomials))
    rows = [[f.get(m,0) for m in mons] for f in polynomials]
    r = fmpz_mat(rows).rank()
    aug = fmpz_mat([row + [z] for row,z in zip(rows,derivative)]).rank()
    print("p H k rows cols Phi rank augmented", p,H,k,len(rows),len(mons),phi,r,aug,
          flush=True)
    assert r == phi-1 and aug == phi


if __name__ == "__main__":
    for p, H in [(3,37),(3,41),(4,47)]:
        cluster(p,H,4*p+5)
