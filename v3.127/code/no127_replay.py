"""Second interval proof for AoGkNbM using a cyclic binary partition.

The variables are k,z,P,Q with the same positive z in both orientations.
All five discriminant tests are omitted. Divide the three scaled mark
values Hc,Jc,Fc by E, using V=Delta/E. Each leaf is checked as it is
generated. Binary addresses and integer volumes certify coverage.
"""
import limit
from collections import Counter
from hashlib import sha256
from math import prod

# Intervals are pairs of arbitrary-precision integers in units of 1/B.
# The factor 3 makes the upper endpoint 4/3 exactly representable.
B = 3 * 2**36
one, two = (B, B), (2*B, 2*B)


class Impossible(Exception):
    pass


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def sub(x, y):
    return x[0]-y[1], x[1]-y[0]


def twice(x):
    return 2*x[0], 2*x[1]


def mul(x, y):
    # Only for two nonnegative quantities.
    assert x[0] >= 0 and y[0] >= 0
    return x[0]*y[0]//B, (x[1]*y[1]+B-1)//B


def div(x, y):
    assert x[0] >= 0 and y[0] > 0
    return x[0]*B//y[1], (x[1]*B+y[0]-1)//y[0]


def positive(x, reason, lower=0):
    # The true value is known to be strictly above lower/B.
    if x[1] <= lower:
        raise Impossible(reason)
    return max(lower, x[0]), x[1]


def equal(x, y, reason):
    if x[1] < y[0] or y[1] < x[0]:
        raise Impossible(reason)


def radius(P, Q, R, z, EE, cap):
    # Solve for beta or alpha. For r=beta or alpha, v=EE-z*C
    # equals (EE-z*(2+Q))/(1+z*r). Since EE=6z+4(1+k),
    # Q<3/4 and r<8/5, we have v>(13z/4+4)/(1+8z/5)>2.
    C = mul(R, add(P, div(one, P)))
    u = positive(sub(C, add(two, Q)), "numerator")
    v = positive(sub(EE, mul(z, C)), "denominator", 2*B)
    lo, hi = div(u, v)
    if lo >= cap:
        raise Impossible("radius")
    return lo, min(hi, cap)


def mark(c, w, a, b, P, Q, X, Y, M, h0, h1, j0, j1, f0, f1, V, d2, name):
    # Here w=c+z. The coordinates in the second orientation have c=k.
    I = positive(sub(mul(w, add(mul(b, c), Q)), mul(c, X)), "I")
    L = positive(sub(mul(w, add(mul(a, c), Y)), mul(c, P)), "L")
    shared = mul(c, V)

    def evaluate(left, right):
        # w*c*V + w*right - c*left
        return positive(sub(mul(w, add(shared, right)), mul(c, left)), "value")

    J = evaluate(j0, j1)
    tO = mul(w, d2)
    equal(mul(tO, J), mul(I, L), name+" J")
    F = evaluate(f0, f1)
    gap = positive(sub(M, mul(b, w)), "m")
    equal(mul(mul(tO, gap), F), mul(add(one, mul(a, w)), mul(I, I)), name+" F")
    H = evaluate(h0, h1)
    distance = positive(sub(one, mul(b, c)), "mark order")
    equal(mul(I, H), mul(mul(distance, w), F), name+" HI")


def exclude(box):
    k, z, P, Q = box
    # P>R(1+z)/(2E+11/4), Q>S(k+z)/(2E+11k/4).
    # Both exceed (5/8)^3/(16+11/4)>1/128.
    P = positive(P, "P", B//128)
    Q = positive(Q, "Q", B//128)
    C, D = add(one, z), add(k, z)
    d = add(one, D)
    E = add(twice(d), z)
    CC, DD = mul(C, C), mul(D, D)
    R, S = div(CC, mul(k, k)), DD
    b = radius(P, Q, R, z, twice(E), B)
    a = radius(Q, P, S, z, twice(E), div(one, k)[1])
    za, zb = mul(z, a), mul(z, b)
    A, H = add(one, za), add(one, zb)
    r, s = mul(H, R), mul(A, S)
    X, Y = mul(r, P), mul(s, Q)
    M, N = div(r, P), div(s, Q)
    # M-zb=(m-1)/B_distance>1 and likewise N-za>1.
    left = positive(sub(M, zb), "left", B)
    right = positive(sub(N, za), "right", B)
    h0 = div(mul(H, mul(P, P)), mul(k, k))
    j1 = mul(A, mul(Q, Q))
    j0 = div(twice(mul(H, P)), mul(CC, right))
    h1 = div(twice(mul(A, Q)), mul(DD, left))
    f0, f1 = mul(P, j0), mul(Q, h1)
    Delta = positive(sub(add(mul(a, b), add(h1, j0)), add(j1, h0)), "Delta")
    V = div(Delta, E)
    d2 = mul(d, d)
    mark(k, D, b, a, Q, P, Y, X, N, j1, j0, h1, h0, f1, f0, V, d2, "O")
    mark(one, C, a, b, P, Q, X, Y, M, h0, h1, j0, j1, f0, f1, V, d2, "N")


DOMAIN = ((5*B//8, B), (0, 4*B//3), (0, 3*B//4), (0, 3*B//4))
ORDER = (2, 3, 1, 0)  # P, Q, z, k, then repeat
LIMIT = 96


def volume(box):
    return prod(hi-lo for lo, hi in box)


def certify():
    cursor = nodes = total = deepest = 0
    reasons, digest = Counter(), sha256()

    def visit(box, depth, address):
        nonlocal cursor, nodes, total, deepest
        nodes += 1
        try:
            exclude(box)
        except Impossible as error:
            # A path of length h corresponds to one block of 2**(LIMIT-h)
            # consecutive addresses on the full binary tree at LIMIT.
            width = 1 << (LIMIT-depth)
            if address*width != cursor:
                raise ArithmeticError("Nonconsecutive leaf addresses")
            cursor += width
            total += volume(box)
            deepest = max(deepest, depth)
            reasons[str(error)] += 1
            digest.update(f"{depth} {address} {error}\n".encode("ascii"))
            return
        axis = ORDER[depth % 4]
        lo, hi = box[axis]
        mid = (lo+hi)//2
        if depth == LIMIT or not lo < mid < hi:
            raise ArithmeticError("Unresolved box")
        lower = box[:axis]+((lo, mid),)+box[axis+1:]
        upper = box[:axis]+((mid, hi),)+box[axis+1:]
        visit(lower, depth+1, 2*address)
        visit(upper, depth+1, 2*address+1)

    visit(DOMAIN, 0, 0)
    leaves = sum(reasons.values())
    if total != volume(DOMAIN) or cursor != 1 << LIMIT or nodes != 2*leaves-1:
        raise ArithmeticError("Incomplete certificate")
    print("Order 30 excluded by cyclic subdivision without discriminant tests.")
    print("Nodes", nodes, "leaves", leaves, "depth", deepest)
    print("Consecutive leaf addresses and total integer volume verified.")
    for label, value in sorted(reasons.items()):
        print(label, value)
    print("Path SHA-256", digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization")
    certify()
