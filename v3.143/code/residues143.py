"""Test the partner and the local Jacobian at every remaining simple root."""
from hashlib import sha256
from pathlib import Path
from math import prod
import json


import limit
root = Path(__file__).resolve().parents[1]
from flint import fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx, nmod_poly

p = 998244353
gpath = root/'data'/'G1787.json'
tpath = root/'data'/'F139.json'
assert sha256(gpath.read_bytes()).hexdigest() == '52279cee195d7e1ff5d25d4995812d9a8a2e8f2a060b891c2dfe476ba073670f'
assert sha256(tpath.read_bytes()).hexdigest() == '1b17019c017c7e4a640ac3af0653867e949243ba864f24d885b9d576454bb41c'
g = nmod_poly(json.loads(gpath.read_bytes()), p)
table = json.loads(tpath.read_bytes())
assert g.degree() == 1787 and len(table) == 323 and all(len(row) == 327 for row in table)
excluded = {
    (1,71287914), (1,112403087), (1,796629713), (1,531792327),
    (1,983011038), (1,636037030), (3,523963447), (3,502706630),
    (4,796721338), (4,142881709), (143,884810928), (143,891395392),
    (244,179157415), (244,531838935), (294,624117075), (294,359588607)
}
simple, heavy, removed = [], [119], set()
for factor, m in g.factor()[1]:
    degree = factor.degree()
    key = degree, int(factor[0])
    if key in excluded:
        assert m == 1 and key not in removed
        removed.add(key)
    elif m == 1:
        simple.append(factor)
    else:
        heavy.extend([m]*degree)
assert removed == excluded and sum(n for n, c in removed) == 1382
assert sorted(heavy, reverse=True) == [127,119,57,57,49,32,20,20,16,10,4]
assert sum(heavy) == 511
assert sorted(f.degree() for f in simple) == [1,1,1,1,2,2,5]
print("After (49), eleven multiple roots contribute 511 and seven simple factors contribute 13.")
z = nmod_poly([0,1], p)
assert g == prod(simple)*prod(f**m for f,m in g.factor()[1] if (f.degree(),int(f[0])) in excluded) * z**127*(z-1)**16*(z+1)**32*(z+2)**4*(z-pow(3,-1,p))**10*(z*z+1)**20*(z-pow(2,-1,p))**49*(z*z-z-1)**57
octic = nmod_poly([-1,-12,-44,-56,56,220,128,72,21], p)
polys = [(-1, (z+3)*(5*z+3)), (0, 2*z+1), (None, (z*z-z+1)*octic)]
h = prod(simple)
assert h.degree() == 13 and h.gcd(h.derivative()) == 1
assert prod(f for a, f in polys) == 210*h

def at_center(rows, center):
    # Value and derivative in the first coordinate, using x=1/u at infinity.
    if center is None:
        return rows[-1], rows[-2]
    value = derivative = 0*z
    for row in reversed(rows):
        derivative = value + center*derivative
        value = row + center*value
    return value, derivative

def report():
    left = [nmod_poly(row,p) for row in table]
    right = [nmod_poly(list(row),p) for row in zip(*table)]
    for center, factors in polys:
        F, Fx = at_center(left, center)
        G, Gx = at_center(right, center)
        J = Fx*G.derivative() - F.derivative()*Gx
        assert not F % factors and not G % factors
        assert J.gcd(factors) == 1
    print('All three pairs of restricted forms vanish. The local Jacobians are units.')
    counts = {-1:0, 0:0, None:0}
    for f in sorted(simple, key=lambda f: (f.degree(),int(f[0]))):
        center, = [a for a, poly in polys if not poly % f]
        K = fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)([int(c) for c in f.coeffs()]),
                           fq_type='FQ_NMOD')
        R = fq_default_poly_ctx(K)
        A = R([K(row) for row in table])
        B = R([K(list(row)) for row in zip(*table)])
        common = A.gcd(B)
        orders = (322-A.degree(),326-B.degree())
        if center is None:
            assert common.degree() == 0 and orders == (1,1)
        else:
            assert orders == (0,0) and common == R([-center,1])
        counts[center] += f.degree()
        print('factor', f.degree(), int(f[0]), 'partner',
              'infinity' if center is None else center, 'degrees', A.degree(), B.degree())
    assert counts == {-1:2, 0:1, None:10}
    print('Unique partners at -1, 0, infinity for 2, 1, 10 simple roots respectively.')

report()
