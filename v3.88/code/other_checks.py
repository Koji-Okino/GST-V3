"""Exact identities and finite local tests for GST v3.88.

Run with Python 3.10+ and SymPy on a system supporting RLIMIT_AS.
Labels are 1 through 5. All computations are over integers or rationals.
"""
import resource
from collections import Counter
from itertools import combinations, permutations, product

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
ceiling = min(n for n in (soft, hard, 27_500_000_000) if n >= 0)
resource.setrlimit(resource.RLIMIT_AS, (ceiling, hard))
if not __debug__:
    raise RuntimeError("Enable assertions for this check.")

from sympy import Rational as rat, diff, expand, symbols

V = (1, 2, 3, 4, 5)
E = tuple(combinations(V, 2))
SPLITS = tuple((i,) for i in V) + E
PROFILE = "111110112112222"
M = dict(zip(SPLITS, map(int, PROFILE), strict=True))


def pair(a, b):
    return (a, b) if a < b else (b, a)


def zero(expr):
    assert expand(expr) == 0, expr


def same_class(e, split):
    return (e[0] in split) == (e[1] in split)


def quartics():
    z = dict(zip(V, symbols("Z1:6")))
    mean = sum(z.values())/5
    p2, p4 = (sum((x-mean)**s for x in z.values()) for s in (2, 4))
    phi = expand((30*p4 - 7*p2**2)/8)

    def grad(expr):
        return tuple(diff(expr, x) for x in z.values())

    K = {}
    dphi = grad(phi)
    zero(sum(dphi))
    points = identities = 0
    for i, j in E:
        J = [h for h in V if h not in (i, j)]
        k = expand(rat(5, 4)*(z[i]-z[j])**2
                   + rat(3, 4)*(z[i]+z[j]-rat(2, 3)*sum(z[h] for h in J))**2
                   - rat(2, 3)*sum((z[a]-z[b])**2 for a, b in combinations(J, 2)))
        K[i, j] = k
        g = expand(k**2 - 4*phi)
        dk, dg = grad(k), grad(g)
        zero(sum(dk))
        for split in SPLITS:
            point = {z[a]: int(a in split) for a in V}

            def at(polys):
                return tuple(p.xreplace(point) for p in polys)

            if len(split) == 2:
                expect = (3, 0, 9) if split == (i, j) else (0, 0, 0)
                assert at(dphi) == (0,)*5
            elif split[0] in (i, j):
                expect = (2, 1, 0)
                assert at(dk) == at(dphi) == tuple(4 if a in split else -1 for a in V)
            else:
                expect = (-1, 1, -3)
            assert at((k, phi, g)) == expect
            if expect[-1] == 0:
                assert at(dg) == (0,)*5
            points += 1

        L = {a: (z[i]-z[a])*(z[j]-z[a]) for a in J}
        for c in J:
            a, b = [h for h in J if h != c]
            zero(-g/3 - ((L[a]+L[b]-L[c])**2 - 4*L[a]*L[b]))
            identities += 1
    assert (points, identities) == (150, 30)
    for x, i, j, a, b in permutations(V):
        zero(K[pair(x, i)] - K[pair(x, j)]
             - 3*(z[i]-z[j])*(z[i]+z[j]-z[a]-z[b]))
    print("Quartics | 150 indicator values and gradients, 120 differences, 30 identities")


def factor_tests():
    # Counter keys (a,) and (a,b) represent D_a and b_ab. The three-entry
    # key ('R', i, a) records the oriented residual R_ia as a formal factor.
    def T(i, a):
        factors = Counter(s for s in SPLITS if same_class((i, a), s))
        factors["R", i, a] += 1
        return factors

    count = 0
    for i, j in E:
        J = [h for h in V if h not in (i, j)]
        for c in J:
            a, b = [h for h in J if h != c]
            P = Counter(pair(x, y) for x in (i, j) for y in J)
            H = P + Counter([(i,), (j,)])
            W = Counter([pair(c, a), pair(c, b)])
            # H times the three complementary pairs equals D_i D_j B/b_ij.
            assert H + W + Counter([pair(a, b)]) == (
                Counter([(i,), (j,)]) + Counter(e for e in E if e != (i, j)))
            ell = {}
            for z in J:
                x, y = [h for h in J if h != z]
                ell[z] = Counter([(x,), (y,), pair(x, y)]*2 +
                                 [("R", i, z), ("R", j, z)])
                assert T(i, z) + T(j, z) == H + ell[z]
            product_terms = Counter([(c,)]*4 + [(a,), (b,)]*2
                                    + [("R", x, y) for x in (i, j) for y in (a, b)])
            assert ell[a] + ell[b] == W + W + product_terms
            count += 1
    assert count == 30

    # With d_i+d_j=d-1, d_c=1, d_a=d_b=m_ij=0, Q has degree zero.
    # After cancellation the right side of the N identity has degree
    # 4 + q_ia + q_ib + q_ja + q_jb = 2 m_ab.
    x, y, u, v, r, s, b = symbols("x y u v r s b")
    degP = x+y+u+v+r+s
    cases = 0
    for d in (2, 3):
        for di in range(d):
            dj = d-1-di
            e = 19-d
            assert d-1 == 18-e
            assert 4*9 - 2*(di+dj+e) == 0
            # x,y,u,v,r,s give m_ia,m_ja,m_ib,m_jb,m_ic,m_jc.
            # Eliminate s by deg P + m_ca + m_cb + m_ab = e below.
            ca, cb = symbols("ca cb")
            sub = {s: e-b-ca-cb-(degP-s)}
            degH = di+dj+degP
            zero((18-degH-ca-cb-b).subs(sub))
            qia = 9-(dj+1+x+v+s+cb)
            qja = 9-(di+1+y+u+r+cb)
            qib = 9-(dj+1+u+y+s+ca)
            qjb = 9-(di+1+v+x+r+ca)
            zero((4+qia+qja+qib+qjb-2*b).subs(sub))
            cases += 1
    assert cases == 5
    print("Factor cancellation | 30 choices of pair and c, 5 degree checks for d=2,3")


def cone():
    z = dict(zip(V, symbols("Z1:6")))
    for a, b in E:
        other = [i for i in V if i not in (a, b)]
        f = 2*(z[a]-z[b])**2-sum((z[u]-z[v])**2 for u,v in combinations(other, 2))
        def at(split, expr):
            return expr.xreplace({z[i]:int(i in split) for i in V})
        assert at((a,b), f) == 0 and all(at((a,b), diff(f,w)) == 0 for w in z.values())
        assert all(at((c,), f) == -2 for c in other)
        assert all(at((c,i), f) == 0 for c in other for i in (a,b))
    print("Quadratic cone | 10 double zeros, 60 incident zeros, 30 nonzero singletons")


def cubic_log_derivatives():
    z = dict(zip(V, symbols("Y1:6")))
    A, B, C, D = symbols("A B C D")

    def velocity(t):
        return A*t**3+B*t**2+C*t+D

    def quotient(i, j):
        x, y = z[i], z[j]
        return A*(x**2+x*y+y**2)+B*(x+y)+C

    for i, j in E:
        zero(velocity(z[i])-velocity(z[j])-(z[i]-z[j])*quotient(i, j))
    for i, j, k, l in permutations(V, 4):
        zero(quotient(i, j)+quotient(k, l)-quotient(i, k)-quotient(j, l)
             - A*(z[i]-z[l])*(z[j]-z[k]))
        zero((z[i]-z[j])*(z[k]-z[l])-(z[i]-z[k])*(z[j]-z[l])
             +(z[i]-z[l])*(z[j]-z[k]))
    print("Cubic interpolation | 10 quotients and 120 ordered quartets, including Plücker signs")


def local_orders():
    # For each possible point, add an arbitrary excess on 35 and 45 to
    # the forced orders. This includes a superset of actual local patterns.
    # A nonzero log residue forces ord(A) exactly. A zero residue gives
    # a lower bound. The same ord(A) must work for all ordered quartets.
    assert sum(M.values()) == 19
    q = {e: 9-sum(n for s, n in M.items() if same_class(e, s)) for e in E}
    assert q == {e: 2 if e in ((3, 5), (4, 5)) else 0 for e in E}
    base = [((), 0)] + [(s, r) for s in SPLITS for r in range(1, M[s]+1)]
    survivors = set()
    count = 0
    for split, r in base:
        for p, t in product(range(3), repeat=2):
            if not p+t:
                continue
            count += 1
            order = {e: r*same_class(e, split) for e in E}
            order[3, 5] += p
            order[4, 5] += t
            exact, bounds = set(), set()
            for i, j, k, l in permutations(V, 4):
                h = (order[pair(i, j)]+order[pair(k, l)]
                     -order[pair(i, k)]-order[pair(j, l)])
                v = -order[pair(i, l)]-order[pair(j, k)]
                if h:
                    exact.add(v-1)
                else:
                    bounds.add(v)
            if not exact or (len(exact) == 1 and all(min(exact) >= v for v in bounds)):
                assert exact == {-1}
                survivors.add((split, r, p, t))
    expected = {((3, 5), r, p, 0) for r, p in product((1, 2), repeat=2)}
    expected |= {((4, 5), r, 0, t) for r, t in product((1, 2), repeat=2)}
    assert count == 160 and survivors == expected
    print("Local orders | 160 patterns, 8 survive, all excess confined to its own pair")


def quartet_signs():
    # The signs s_ij are those of the nonzero scalar residuals of T_ij
    # in increasing index order. Include the middle minus sign of Plücker.
    clean = tuple(e for e in E if e not in ((3, 5), (4, 5)))
    assert M[1, 2] == 0 and M[3, 4] == 2
    assert all(M[e] == 1 for e in ((1, 3), (2, 4), (1, 4), (2, 3)))
    counts = Counter()
    for signs in product((-1, 1), repeat=len(clean)):
        s = dict(zip(clean, signs))
        a = s[1, 2]*s[3, 4]
        b = -s[1, 3]*s[2, 4]
        c = s[1, 4]*s[2, 3]
        if b != c or b != -a:
            continue
        same = tuple(-s[1, j]*s[2, 5] == s[1, 5]*s[2, j] for j in (3, 4))
        counts[same] += 1
    assert counts == {(False, True): 32, (True, False): 32}
    print("Quartet signs | 256 assignments, 64 compatible, 32 in each orientation")


if __name__ == "__main__":
    quartics()
    factor_tests()
    cone()
    cubic_log_derivatives()
    local_orders()
    quartet_signs()
