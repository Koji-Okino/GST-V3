"""Evaluate the affine-row obstruction directly in a finite field.

Use the four arrays in point136.json. At each of six nonzero scales,
divide the polynomials in xi over the field before evaluating at 0 or 1.
No symbolic affine matrix or precomputed minor is used.
"""

import json
import sys
from itertools import permutations
from math import prod
from pathlib import Path

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "code"))
import limit
from flint import fmpz, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx


def point():
    prime = 2287
    assert fmpz(prime).is_prime()
    data = json.loads((root / "data" / "point136.json").read_text("utf-8"))
    assert set(data) == {"T", "w", "R", "z"}
    for key, row in data.items():
        assert len(row) == 262 + int(key == "T")
        assert all(type(x) is int and 0 <= x < prime for x in row)
    modulus = fmpz_mod_poly_ctx(prime)(data["T"])
    assert modulus.is_monic() and modulus.degree() == 262 and modulus.is_irreducible()
    field = fq_default_ctx(modulus=modulus, var="t", fq_type="FQ_NMOD")
    t = field.gen()
    w, R, z = (field(data[name]) for name in ("w", "R", "z"))
    assert t.to_list() == [0, 1] + [0] * 260
    assert [x.to_list() for x in (w, R, z)] == [data[k] for k in ("w", "R", "z")]

    # GST v3.134 (21)-(25), (39). The normalization is x=1.
    d = t*w
    T, W = t-1, w-1
    J, K = T**2, W**2
    P, Q = R + t*(2-d), 1 + R*w*(2-d)
    D, S = P + R*Q, Q + P*z
    assert t*w*R*P*Q*T*W*(d-1)*(d*d-3*d+1)*D*z != 0
    C = P*Q*(2-t+z*(2-w))
    U = C + t*T*D - P*S
    V = C + w*W*D*z - Q*S
    a = (1+t)*J*D + U - J*C
    b = (1+w)*K*D*z + V - K*C
    assert a*a == 4*t*t*D*J*U and b*b == 4*w*w*D*K*z*V
    assert K*z*R*U == J*V
    assert J*K*S*(P+Q*z) == K*z*(2*U-w*a) + J*(2*V-t*b) + 2*(t+w)*z*J*K*D
    u = a/(2*t*D*J)
    v = b/(2*w*D*K*z)
    assert u*v != 0 and u*u*R == v*v
    x, p, y, q = field(1), t, z, w*z
    k0 = (1+u*u)*x + (1-2*u)*p
    assert k0 == (1+v*v)*y + (1-2*v)*q
    ell = k0 + p + q - 2*x - 2*y
    assert k0*ell*(x-p)*(y-q)*(u*x-p)*(v*y-q) != 0
    return field, u, v, x, p, y, q


def at_scale(field, u, v, x, p, y, q, r):
    # GST v3.130 (21)-(24). Each entry is obtained in the basis (s,tau,1).
    xi = fq_default_poly_ctx(field).gen()
    K = xi - 1
    alpha = r*u*p
    beta = 1-r*v*q
    A, B = xi-alpha, xi-beta
    W, V = r*u*u*x-xi, K+r*v*v*y
    I = xi*K + r*((1-xi)*x+xi*q)
    L = xi*K + r*((1-xi)*p+xi*y)
    N = (K*r*u*x, xi*(alpha-1), xi*K)
    O = (-K*beta, xi*r*v*y, xi*K)
    rho = [(L*o*W + 2*A*B*K*n) % I for o,n in zip(O,N)]
    eta = [(I*n*V - 2*A*B*xi*o) % L for o,n in zip(O,N)]
    assert all(f.degree() < 2 for f in rho+eta)
    R = [f(field(0))/(r*r*x) for f in rho]
    S = [f(field(1))/(r*r*y) for f in eta]
    D = [q*a-f(field(1))/(r*r) for a,f in zip(R,rho)]
    E = [p*a-f(field(0))/(r*r) for a,f in zip(S,eta)]
    C = [2*(r*u*x+beta), 2*(alpha-1-r*v*y), r*((1+u*u)*x-q)-2*beta]
    AB = (u+1)*((u+1)*x+(1-3*u)*p)
    CD = (x+p)*(u*x+(1-2*u)*p)
    F = [CD*a-AB*(b-p*c) for a,b,c in zip(R,E,S)]
    return D,E,C,F,R,S


def matrix():
    args = point()
    samples = [at_scale(*args, r) for r in range(1, 7)]
    D,E,C,F,R,S = zip(*samples)
    for group in (R,S,F):
        for col in zip(*group):
            assert all(a-3*b+3*c-d == 0 for a,b,c,d in zip(col,col[1:],col[2:],col[3:]))

    # The constant coefficient of a quadratic is 3f(1)-3f(2)+f(3).
    const = [3*a-3*b+c for a,b,c in zip(*F[:3])]
    m = const[-1]
    assert all(2*f+m*(2*a-b) == 0 for f,a,b in zip(const,C[0],C[1]))
    T = [[(2*f+m*c)/r for f,c in zip(fr,cr)] for r,(fr,cr) in enumerate(zip(F,C),1)]
    rows = []
    for group in (D,E,C,T):
        left = [2*a-b for a,b in zip(*group[:2])]
        right = [b-a for a,b in zip(*group[:2])]
        for r, actual in enumerate(group,1):
            assert actual == [a+r*b for a,b in zip(left,right)]
        rows.append(left+right)
    return rows


def main():
    rows = matrix()
    det = 0
    for order in permutations(range(4)):
        inversions = sum(i>j for k,i in enumerate(order) for j in order[k+1:])
        det += (-1)**inversions * prod(rows[i][j] for i,j in enumerate(order))
    assert det != 0
    digit = int(det.to_list()[0])
    assert digit == 852
    print("Irreducible degree 262 over F_2287. Four equations and open factors checked.")
    print("Direct remainders at scales 1 through 6. All four rows are affine.")
    print("Minor 0123 is nonzero. Constant coefficient in the power basis:", digit)


if __name__ == "__main__":
    main()
