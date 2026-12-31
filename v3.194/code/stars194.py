"""Polynomial checks over Z for the six residual stars."""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(("u", "v", "w", "r", "z", "s", "p", "q", "a0", "a1", "b0", "b1"))
u, v, w, r, z, s, p, q, a0, a1, b0, b1 = ring.gens()
t = z*z

# Degree three. Cancel A' and set C to one. The last denominator
# is multiplied by D/C, cleared here by multiplying by u^2-v^2.
def prod_at(x):
    return (x+u)*(x+v)*(x+w)

for x in (u, v):
    assert prod_at(x)*(x-w) == 2*(u+v)*(x*x-w*w)*x
assert prod_at(w)*(u*u-v*v)*(w-v)*(u-w) == (
    2*(u+v)*(u*u-w*w)*(w*w-v*v)*w*(u-v)
)
# Clear (v-u)(u-w)(v-w) in the interpolation residual.
assert ((v-w)*u*(v-w)+(w-u)*v*(u-w)+(v-u)*w*(u-v)
        == (v+w)*(v-u)*(u-w))
print("Degree 3: three values and the interpolation residual verified.")

def det(a, b, c):
    return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))

def check(u, v, w, r):
    U, V, W, R = u*u, v*v, w*w, r*r
    K = (U-W)*(t-V)*(t-R)+(V-R)*(t-U)*(t-W)
    assert K == (U-R)*(t-V)*(t-W)+(V-W)*(t-U)*(t-R)
    k = [(U-W)*V*R+(V-R)*U*W, -(U-W)*(V+R)-(V-R)*(U+W), U-W+V-R]
    e = [u*v*w*r, u*v+w*r+(u+v)*(w+r), 1]
    o = [u*v*(w+r)+w*r*(u+v), u+v+w+r, 0]
    assert K == sum(k[i]*t**i for i in range(3))
    E = sum(e[i]*t**i for i in range(3))
    O = o[0]+o[1]*t
    Ji = (z-u)*(z-v)*(z-w)*(z-r)
    Jh = (z+u)*(z+v)*(z+w)*(z+r)
    assert E-z*O == Ji and E+z*O == Jh
    Lh, Li = a0+a1*z, b0+b1*z
    assert Lh*Ji-Li*Jh == (Lh-Li)*E-z*(Lh+Li)*O
    assert Lh*Ji-Li*Jh != (Lh-Li)*E+z*(Lh+Li)*O
    P = (u+v)*(u+w)*(u+r)*(v+w)*(v+r)*(w+r)
    assert det(k, e, o) == -P*(u+v-w-r)
    assert det(k, e, [0, o[0], o[1]]) == P*(u*v*w+u*v*r-u*w*r-v*w*r)
    return K, E, O, Ji, Jh

check(u, v, w, r)
print("Degree 4: both pairings, both quartics, signed expansion before (66) and two determinants verified.")
K, E, O, Ji, Jh = check(s+p, s-p, s+q, s-q)
assert K == 2*(p*p-q*q)*(E-s*O)
assert z*K == (p*p-q*q)*((z+s)*Ji+(z-s)*Jh)
print("Equal sums: both identities for the forced positions verified.")
