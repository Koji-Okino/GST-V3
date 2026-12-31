"""Integer certificates for global height balance on a final column list.

The keys Y, c.Y and Pj denote u_MY, u_cY-u_MY and
u_M(P1)-u_M(Pj)+E1-Ej, respectively. The first sums to a positive
height. The other two sum to zero by (6) of v3.109 and the degree-nine
factorizations on the five base planes.
"""
import limit
from linear import P


def verify(ys, cs, columns, weights):
    """Check that a strictly positive global sum is nonpositive on each column."""
    assert columns and 'M1' in cs
    assert all(type(x) is int and x != 0 for x in weights.values())
    positive = [weights.get(y, 0) for y in ys]
    assert min(positive) >= 0 and max(positive) > 0
    for v in columns:
        contacts = {(c, y): v[4 + i*len(ys) + j]
                    for i, c in enumerate(cs) for j, y in enumerate(ys)}
        values = {y: contacts['M1', y] for y in ys}
        for (c, y), a in contacts.items():
            if c != 'M1':
                values[c + '.' + y] = a - values[y]
        def at_m(plane):
            return sum(values[y] for y in ys if y in plane)
        for i, plane in enumerate(P[1:]):
            values[plane] = v[i] + at_m(P[0]) - at_m(plane)
        assert sum(a*values[tag] for tag, a in weights.items()) <= 0
