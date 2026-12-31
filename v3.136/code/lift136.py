"""Check the lift through p^7 by direct monic quotient-ring arithmetic.

This check gets the four Jacobian columns from finite differences of
step p modulo p^2. It does not use derivative polynomials or field136.
"""
import limit
from flint import fmpz_mod_poly_ctx, fq_default_ctx
from pathlib import Path
import json
p = 2287
data = Path(__file__).resolve().parents[1] / 'data'
point = json.loads((data/'point136.json').read_text('ascii'))
psi = json.loads((data/'H131.json').read_text('ascii'))
k = fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)(point['T']), var='t', fq_type='FQ_NMOD')
P = fmpz_mod_poly_ctx(p**7)
mod = P(point['T'])
assert mod.degree() == 262 and mod.is_monic()

def equations(t,w,R,z):
    T,W = t-1,w-1
    J,K = T*T%mod,W*W%mod
    h = (2-t*w)%mod
    A,B = (R+t*h)%mod,(1+R*w*h)%mod
    D,S = (A+R*B)%mod,(B+A*z)%mod
    c = A*B*(2-t+z*(2-w))%mod
    u = (c+t*T*D-A*S)%mod
    v = (c+w*W*D*z-B*S)%mod
    a = (J*((1+t)*D-c)+u)%mod
    b = (K*((1+w)*D*z-c)+v)%mod
    return [f%mod for f in (
        a*a-4*t*t*D*J*u,
        b*b-4*w*w*D*K*z*v,
        K*z*R*u-J*v,
        K*z*(2*u-w*a)+J*(2*v-t*b)+J*K*(2*(t+w)*z*D-S*(A+B*z)))]

def level(f,q):
    v = [int(i) for i in f]
    assert all(i%q == 0 for i in v)
    return k([(i//q)%p for i in v]) if v else k(0)

def solve(jac, y):
    rows = [row[:] + [value] for row,value in zip(jac,y,strict=True)]
    det = k(1)
    for i in range(4):
        j = next(j for j in range(i,4) if rows[j][i])
        if i!=j:
            rows[i],rows[j] = rows[j],rows[i]
            det = -det
        pivot = rows[i][i]
        det *= pivot
        rows[i] = [a/pivot for a in rows[i]]
        for j in range(4):
            if j!=i:
                rows[j] = [a-rows[j][i]*b for a,b in zip(rows[j],rows[i])]
    assert int(det.to_list()[0]) == 1176
    return [row[4] for row in rows]

x = [P.gen()]+[P(point[name]) for name in ('w','R','z')]
base = equations(*x)
cols = []
for i in range(4):
    y = x[:]
    y[i] += p
    cols.append([level(a-b,p) for a,b in zip(equations(*y),base)])
jac = [list(r) for r in zip(*cols)]
for j in range(1,7):
    rhs = [-level(f,p**j) for f in equations(*x)]
    corr = solve(jac,rhs)
    x = [a+p**j*P(v.to_list()) for a,v in zip(x,corr)]
    for f in equations(*x):
        level(f,p**(j+1))
    d = x[0]*x[1]%mod
    y = P(0)
    for c in reversed(psi):
        y = (y*d+c)%mod
    level(y,p**(j+1))
    print('Lift modulo 2287^'+str(j+1),'four equations and Psi verified, correction digits',
          *(int(v.to_list()[0]) for v in corr))
print('Jacobian from finite differences, determinant digit 1176.')
