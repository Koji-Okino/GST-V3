"""Verify the cached gcd via the two modular projections in v3.142."""
from pathlib import Path
import json
import sys

import limit
root = Path(__file__).resolve().parents[1]
from common142 import projected, resultant, P, nmod_poly

z = nmod_poly([0, 1], P)
q2, rem = divmod(projected(), z**4730 * (z-1)**4075 * (z+1)**2660)
assert not rem
s = resultant()
assert (188792-q2.degree(), 241056-s.degree()) == (119, 22810)
g = q2.gcd(s)
assert g.degree() == 1787
expected = json.loads((root/"data"/"G1787.json").read_bytes())
assert [int(c) for c in g.coeffs()] == expected
print("The monic affine gcd agrees in all 1788 coefficients. Order at infinity 119.")
