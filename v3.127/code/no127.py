"""Exclude the order AoGkNbM by fixed-point interval subdivision.

Each endpoint is an unbounded Python integer in units of 2**-28.
All operations round outwards. Only Reject closes a leaf.
"""
import limit
from collections import Counter
from hashlib import sha256

SCALE = 1 << 28


class Reject(Exception):
    """A necessary condition fails throughout this box."""


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise Reject("empty intersection")
        self.lo, self.hi = lo, hi

    def __add__(self, y):
        if isinstance(y, int):
            return Interval(self.lo + y*SCALE, self.hi + y*SCALE)
        return Interval(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        if isinstance(y, int):
            return self + (-y)
        return Interval(self.lo - y.hi, self.hi - y.lo)

    def __rsub__(self, y):
        return Interval(y*SCALE - self.hi, y*SCALE - self.lo)

    def __mul__(self, y):
        if isinstance(y, int):
            assert y >= 0
            return Interval(self.lo*y, self.hi*y)
        a, b, c, d = self.lo, self.hi, y.lo, y.hi
        if a >= 0 and c >= 0:
            low, high = a*c, b*d
        else:
            products = (a*c, a*d, b*c, b*d)
            low, high = min(products), max(products)
        return Interval(low//SCALE, -(-high//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, y):
        # Used only for nonnegative numerators and strictly positive denominators.
        assert self.lo >= 0 and y.lo > 0
        return Interval(self.lo*SCALE//y.hi, -(-self.hi*SCALE//y.lo))

    def square(self):
        lo, hi = self.lo, self.hi
        low = 0 if lo <= 0 <= hi else min(lo*lo, hi*hi)
        return Interval(low//SCALE, -(-max(lo*lo, hi*hi)//SCALE))

    def meet(self, y):
        return Interval(max(self.lo, y.lo), min(self.hi, y.hi))

    def at_least(self, endpoint):
        return Interval(max(self.lo, endpoint), self.hi)

    def positive(self, label):
        if self.hi <= 0:
            raise Reject(label)
        return self.at_least(0)

    def zero(self, label):
        if not self.lo <= 0 <= self.hi:
            raise Reject(label)


ONE = Interval(SCALE, SCALE)
THREE_QUARTERS = Interval(3*SCALE//4, 3*SCALE//4)


def inverse_distance(P, Q, R, z, E, limit):
    # C=R*(P+1/P) is decreasing in P below 1. Enclose its value
    # on the two endpoints before multiplying by the interval R.
    assert 0 < P.lo <= P.hi < SCALE
    low = P.hi + SCALE*SCALE//P.hi
    high = P.lo - (-SCALE*SCALE//P.lo)
    C = R * Interval(low, high)
    f = (C-Q-2).positive("distance numerator")
    v = (2*E-z*C).positive("distance denominator")
    cap = limit.hi
    if f.lo*SCALE >= cap*v.hi:
        raise Reject("distance cap")
    # v may have zero as its lower interval endpoint. In that case
    # we use the geometric cap alone for the upper bound.
    top = min(cap, -(-f.hi*SCALE//v.lo)) if v.lo else cap
    return Interval(f.lo*SCALE//v.hi, top)


def side(label, c, C, a, b, P, Q, X, Y, M, h, j, f, U, E, d2):
    # c = z*nu on this side, and C = c+z.  Reflected arguments
    # use the SAME z, with c = z*omega instead.
    I = (b*C*c + C*Q - c*X).positive(label+" I")
    L = (a*C*c + C*Y - c*P).positive(label+" L")

    def value(pair):
        return (C*c*U + E*(C*pair[1] - c*pair[0])).positive(label+" value")

    H, J, F = map(value, (h, j, f))
    (I*H - (1-c*b)*C*F).zero(label+" HI")
    (C*d2*J - E*I*L).zero(label+" J")
    delta = (M-b*C).positive(label+" m")
    (C*d2*delta*F - E*(1+a*C)*I.square()).zero(label+" F")


def test(box):
    k, z, P, Q = box
    (2*(1+k)-3*z).positive("distance sum")
    C, D = 1+z, k+z
    R, S = (C/k).square(), D.square()
    E = 3*z+2*(1+k)
    P = P.at_least((R*C/(2*E+(2+THREE_QUARTERS))).lo)
    Q = Q.at_least((S*D/(2*E+(2+THREE_QUARTERS)*k)).lo)
    b = inverse_distance(P, Q, R, z, E, ONE)
    a = inverse_distance(Q, P, S, z, E, ONE/k)
    zb, za = z*b, z*a
    X, Y = (1+zb)*R*P, (1+za)*S*Q
    (4*Q*zb-(X-Q-zb).square()).positive("I discriminant")
    (4*P*za-(Y-P-za).square()).positive("L discriminant")
    M = ((1+zb)*R/P).meet(2+2*E*b+Q-X)
    N = ((1+za)*S/Q).meet(2+2*E*a+P-Y)
    # M-zb=(m-1)/B>1, N-za=(n-1)/A>1.
    h0, j1 = (1+zb)*(P/k).square(), (1+za)*Q.square()
    j0 = 2*(1+zb)*P/(C.square()*(N-za).at_least(SCALE))
    h1 = 2*(1+za)*Q/(D.square()*(M-zb).at_least(SCALE))
    h, j, f = (h0, h1), (j0, j1), (P*j0, Q*h1)
    U = (a*b-h0-j1+j0+h1).positive("normalization")
    common = (z*U).square()/E
    for u, v in (h, j, f):
        (2*z*U*(u+v)-E*(u-v).square()-common).positive("HJF discriminant")
    d2 = (1+k+z).square()
    side("N", ONE, C, a, b, P, Q, X, Y, M, h, j, f, U, E, d2)
    side("O", k, D, b, a, Q, P, Y, X, N, j[::-1], h[::-1], f[::-1], U, E, d2)


def verify():
    start = (Interval(5*SCALE//8, SCALE), Interval(0, (4*SCALE+2)//3),
             Interval(0, 3*SCALE//4), Interval(0, 3*SCALE//4))
    weights = (3, 1, 3, 3)
    stack = [(start, 0)]
    counts, digest = Counter(), sha256()
    depth_max = nodes = 0
    while stack:
        box, depth = stack.pop()
        nodes += 1
        depth_max = max(depth_max, depth)
        try:
            test(box)
        except Reject as reason:
            tag = str(reason)
            counts[tag] += 1
            row = " ".join(f"{u.lo} {u.hi}" for u in box)
            digest.update((row+" "+tag+"\n").encode("ascii"))
            continue
        j = max(range(4), key=lambda i: weights[i]*(box[i].hi-box[i].lo))
        lo, hi = box[j].lo, box[j].hi
        mid = (lo+hi)//2
        if not lo < mid < hi:
            raise ArithmeticError("Unresolved box at the precision limit")
        for sub in (Interval(mid, hi), Interval(lo, mid)):
            stack.append((box[:j]+(sub,)+box[j+1:], depth+1))
    leaves = sum(counts.values())
    assert nodes == 2*leaves-1
    assert (nodes, leaves, depth_max) == (223323, 111662, 27)
    assert digest.hexdigest() == "84841830e353fa20059b175a12b5fe5d4abc99a46df239d8fa35447d63fef59c"
    print("NO order 30 excluded. Nodes:", nodes, "leaves:", leaves, "depth:", depth_max)
    for name, number in sorted(counts.items()):
        print(name, number)
    print("Leaf SHA-256:", digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization")
    verify()
