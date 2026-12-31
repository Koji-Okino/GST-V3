"""GST v3.82. Exact incidence and parity checks for the forty curves.

Linux or WSL, Python 3.10+, SymPy. Run without Python optimization.
The inputs are the six square coordinates and the local tangent cones.
The program checks the intersection calculation and numerical obstruction.
It assumes the geometric facts proved in the paper, including the Picard
rank bound. It constructs no sextic example.
"""
import resource
from itertools import combinations, product
from math import prod

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))

from sympy import Matrix, QQ_I, diag, zeros

if not __debug__:
    raise RuntimeError("Run without -O")

I = (1, 2, 3, 4, 5)
J = I[1:]
EDGES = tuple(combinations(I, 2))
CONICS = tuple(combinations(J, 2))
PAIRS = tuple((e, f) for e, f in combinations(EDGES, 2) if set(e).isdisjoint(f))
SIDES = {(1, 2), (2, 3), (3, 4), (4, 5), (1, 5)}
OUT = {e: tuple(i for i in I if i not in e) for e in EDGES}
SIGNS = tuple((1, s, t) for s, t in product((1, -1), repeat=2))
CURVES = tuple(product(EDGES, SIGNS))
IDX = {curve: n for n, curve in enumerate(CURVES, start=1)}
# Matrix row 0 is the pullback of the hyperplane class H.
K = QQ_I
IM = K(0, 1)


def key(a, b):
    return (min(a, b), max(a, b))


def root(v):
    """Fixed square roots of 1 and -1 over the Gaussian rationals."""
    assert v in (1, -1)
    return K.one if v == 1 else IM


def sign(v):
    assert v == K.one or v == -K.one
    return 1 if v == K.one else -1


def orientation(a, b):
    assert a != b
    return 1 if a < b else -1


def coordinates(t):
    """All projective sign choices with X_ab^2 = t_b - t_a for a < b.

    For a tangent direction t is supported on the three labels of a
    collapsed triple. Fix the first nonzero coordinate up to common sign.
    """
    edges = tuple(combinations(sorted(t), 2))
    active = [(e, root(t[e[1]] - t[e[0]])) for e in edges if t[e[0]] != t[e[1]]]
    assert active
    for tail in product((1, -1), repeat=len(active) - 1):
        x = dict.fromkeys(edges, K.zero)
        for (e, z), s in zip(active, (1,) + tail):
            x[e] = s*z
        for a, b, c in combinations(sorted(t), 3):
            assert x[a, b]**2 + x[b, c]**2 == x[a, c]**2
        yield x


def exceptional(k, x):
    """Read the node with isolated label k. The triple has t=1, k has t=0."""
    y = [x[key(k, h)]/root(orientation(k, h)) for h in J if h != k]
    return (1, k), tuple(sign(z/y[0]) for z in y)


def conic(e, x, tangent=None):
    """Read ratios at a smooth point, or the missing ratio on the blowup."""
    a, b = e
    assert x[e] == K.zero
    s = [1]
    for h in OUT[e][1:]:
        ak, bk = key(a, h), key(b, h)
        data = x
        if x[bk] == K.zero:
            assert tangent is not None and x[ak] == tangent[e] == K.zero
            data = tangent
        alpha = root(orientation(a, h)*orientation(b, h))
        s.append(sign(data[ak]/(alpha*data[bk])))
    return e, tuple(s)


def conjugate(x):
    return {e: K(z.x, -z.y) for e, z in x.items()}


def character(e, s, f):
    """Product of the two sector signs indexed by the labels of f."""
    assert set(e).isdisjoint(f)
    return prod(s[OUT[e].index(i)] for i in f)


def cross(e, f):
    return sum(e[0] < i < e[1] for i in f) == 1


def incidences():
    M = zeros(41)
    M[0, 0] = 8
    for (e, s), i in IDX.items():
        M[i, i] = -2
        M[i, 0] = M[0, i] = 2*int(e in CONICS)
    bar = {}

    def register(p, q, pc, qc):
        i, j = IDX[p], IDX[q]
        assert i != j and M[i, j] == 0
        M[i, j] = M[j, i] = 1
        for r, rc in ((p, pc), (q, qc)):
            assert bar.setdefault(r, rc) == rc

    smooth = exceptional_hits = nodes = 0
    for e, f in PAIRS:
        if e in CONICS and f in CONICS:
            t = {i: int(i in f) for i in J}
            for x in coordinates(t):
                xc = conjugate(x)
                register(conic(e, x), conic(f, x), conic(e, xc), conic(f, xc))
                smooth += 1
    for k in J:
        triple = tuple(i for i in J if i != k)
        for x in coordinates({i: int(i != k) for i in J}):
            nodes += 1
            xc = conjugate(x)
            directions = set()
            for e in combinations(triple, 2):
                for d in coordinates({i: int(i not in e) for i in triple}):
                    directions.add(tuple(d.values()))
                    register(exceptional(k, x), conic(e, x, d),
                             exceptional(k, xc), conic(e, xc, conjugate(d)))
                    exceptional_hits += 1
            assert len(directions) == 6
    assert (nodes, smooth, exceptional_hits) == (16, 24, 96)
    assert set(bar) == set(CURVES) and all(bar[bar[c]] == c for c in CURVES)
    assert M == M.T and all(sum(M[i, j] for j in range(1, 41) if j != i) == 6
                            for i in range(1, 41))
    print("16 nodes, 24 smooth crossings, 96 intersections on exceptional curves.")
    return M, bar


def intersection_basis(M, bar):
    def vector(e, f=None):
        col = zeros(41, 1)
        for s in SIGNS:
            col[IDX[e, s]] = character(e, s, f) if f else 1
        return col

    H = zeros(41, 1)
    H[0] = 1
    sums = {e: vector(e) for e in EDGES}
    for e in CONICS:
        # Pullback of X_ab=0 includes the exceptional curves over its nodes.
        relation = H - sums[e] - sum((sums[1, k] for k in J if k not in e), zeros(41, 1))
        assert M*relation == zeros(41, 1)
    for e in EDGES:
        fs = list(combinations(OUT[e], 2))
        gram = Matrix([[character(e, s, f) for f in fs] for s in SIGNS])
        assert gram.T*gram == diag(4, 4, 4)
        assert all(prod(character(e, s, f) for f in fs) == 1 for s in SIGNS)
        for s in SIGNS:
            ec, sc = bar[e, s]
            assert ec == e
            for f in fs:
                assert character(e, sc, f) == (-1)**cross(e, f)*character(e, s, f)
    cols = [H] + [sums[1, k] for k in J]
    for e, f in PAIRS:
        signs = set()
        for s, t in product(SIGNS, repeat=2):
            entry = int(M[IDX[e, s], IDX[f, t]])
            signs.add((2*entry-1)*character(e, s, f)*character(f, t, e))
        assert len(signs) == 1
        epsilon = signs.pop()
        ne, nf = vector(e, f), vector(f, e)
        assert M*(ne + epsilon*nf) == zeros(41, 1)
        cols.append(ne)
    A = Matrix.hstack(*cols)
    assert A.shape == (41, 20)
    assert A.T*M*A == diag(8, *([-8]*19))
    assert M[1:, 1:].rank() == M.rank() == 20
    print("40-curve Gram rank 20. Adding H gives rank 20.")
    print("15 disjoint pairs, 240 signed incidences, 120 conjugation checks.")
    print("Six hyperplane decompositions and 15 contrast relations verified.")
    print("Orthogonal basis of 20 classes with diagonal 8 and nineteen copies of -8.")


def parity():
    # q is even. Record q/2 modulo 2. Crossing pairs have zero contrast.
    assert all(cross(e, f) == (e not in SIDES and f not in SIDES) for e, f in PAIRS)
    free = tuple((e, f) for e, f in PAIRS if not cross(e, f))
    assert len(free) == 10
    before, after = [], []
    for bits in product((0, 1), repeat=len(free)):
        q = dict(zip(free, bits))
        if any(sum(v for pair, v in q.items() if e in pair) % 2 != 1 for e in EDGES):
            continue
        odd = sum(v for (e, f), v in q.items() if e in SIDES and f in SIDES)
        before.append(odd)
        if (18**2-4*6**2-4*sum(bits)) % 8 == 0:
            after.append(odd)
    assert sorted(before) == [0, 5] and after == [0]
    # Each bin has mass (6 +/- q)/2.
    assert all((6+q)//2 % 2 == 1 for q in range(-6, 7, 2) if q % 4 == 0)
    print("1024 bit patterns, two after edge parities, one after integrality.")
    print("All five side-side contrasts vanish modulo four. Both bins have odd mass.")


if __name__ == "__main__":
    intersection_basis(*incidences())
    parity()
