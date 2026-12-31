"""GST v3.114. Stationary L, motion word 112222122.

Recompute the contact graph, then its two alternatives at u_GL > 0.
Only exact integer and rational arithmetic is used. Column numbers start at zero.
Requires the unchanged contacts.py, local.py, limit.py and v3.112 partials.py.
"""
import limit
from itertools import product

from contacts import system, dirs, dot, dotrow, planes, res
from local import check2, inds, span
from partials import ideals
from sympy import symbols, expand, cancel, groebner, QQ


def graph():
    s = system('112222122')
    assert s['marks'] == ['G1', 'K1', 'L1', 'M1']
    assert s['labels'] == 'ABFHIJLNOQZPSWV'
    raw, peak, _ = dirs(s)
    loops, _ = check2(s, raw, False)
    final, _ = check2(s, loops, True)
    stats = s['n'], len(s['eq']), peak, len(raw), len(loops), len(final)
    assert stats == (54, 33, 12938, 2180, 218, 122)
    print('112222122: coordinates, input rows, peak, rays, loops, pairs:', *stats)
    cols = list(final.values())
    assert cols == sorted(cols)
    adj = [set(inds(mask)) for mask in s['adj']]
    assert all(i in adj[i] and all(i in adj[j] for j in adj[i])
               for i in range(len(cols)))

    def value(j, row):
        return dot(cols[j], dotrow(row))

    def contact(j, mark, y):
        assert (mark+'1', y) in s['key']
        return value(j, s['u'](mark+'1', y))

    def order(j, y):
        return value(j, s['x'][y])

    def levels(j):
        return tuple(value(j, row) for row in s['top'])

    active = {j for j in range(len(cols)) if contact(j, 'G', 'L')}
    assert sorted(active) == [93,94,97,98,99,102,103,104,105,106,107,108,
                              111,113,115,116,117,118,119,120,121]
    print('GL-positive columns:', *sorted(active))
    bad = {j for j in active if len(set(levels(j))) != 1}
    assert bad == {93,94}
    assert adj[93] == {64,65,93,94} and adj[94] == {64,93,94}
    pool = set().union(*(adj[j] for j in active-bad))
    assert len(pool) == 28 and pool.isdisjoint(bad)
    print('Ordinary neighborhood union:', *sorted(pool))
    for j in pool:
        assert not any(levels(j)) and not value(j, s['la'])
        assert all(order(j,y)==0 for y in s['labels'])
        assert contact(j,'L','I') == 0
    assert [j for j in pool if contact(j,'L','N')] == [30]
    assert contact(30,'L','N') == contact(30,'L','H') == 1
    print('Ordinary: all orders zero, LI absent, LN only at 30 with LH=1.')

    # All linear relations and inequalities below hold for positive sums.
    # Here d is the column contribution to ord(L(0)), not a pole order.
    for j in sorted(set().union(*(adj[i] for i in bad))):
        d = contact(j,'G','L')
        assert d == int(j in bad)
        assert value(j,s['la']) == 2*d
        for y in s['labels']:
            assert order(j,y) == (2*d if y in 'JPS' else -int(y=='Z' and j==93))
        for y in 'ABFHIJLNOQ':
            expected = 0 if y in 'AFH' else (2 if y=='I' else 1)
            assert contact(j,'G',y) == expected*d
        assert contact(j,'K','A') >= 2*d and contact(j,'K','N') >= 2*d
        assert contact(j,'L','O') == contact(j,'L','V') == 2*d
        nz = [c[0]+y+'='+str(k) for (c,y),k in zip(s['key'],cols[j]) if k]
        print('Exceptional pool column',j,'contacts',*nz)
    print('Neighbors of 93:', *sorted(adj[93]))
    print('Neighbors of 94:', *sorted(adj[94]))
    return s, pool, contact


def ordinary(s, pool, contact):
    labels = s['labels']
    tracked = {y for y in labels if ('G1',y) in s['key']}
    assert tracked == set(labels)-{'P'}
    masks = {frozenset(y for y in tracked if contact(j,'G',y)) for j in pool}
    rows = [[labels.index(y) for y in p+r if y in labels] for p,r in zip(planes,res)]
    ranges = [range(int(y=='L'),s['cap'][y]+1) for y in labels]
    ntest = nrank = nkeep = nq = ns = 0
    print('G multiplicities in order',labels,'after span and support tests:')
    for v in product(*ranges):
        ntest += 1
        a = [int('G' in p)+sum(v[k] for k in row) for p,row in zip(planes,rows)]
        if any(span(sum(1<<j for j,h in enumerate(a) if h>q))>>i&1
               for i,q in enumerate(a)):
            continue
        nrank += 1
        support = {y for y,t in zip(labels,v) if t and y in tracked}
        if set().union(*(m for m in masks if m<=support)) != support:
            continue
        nkeep += 1
        assert set('AHILN') <= support
        print(''.join(map(str,v)))
        if 'Q' in support:
            nq += 1
            assert set('FJZ') <= support
            if 'S' not in support:
                ns += 1
                assert v[labels.index('H')] == v[labels.index('I')] == 2
                assert 'O' in support
    counts = ntest, nrank, nkeep, nq, ns
    assert counts == (186624,101,41,33,8)
    print('Total, span, support, Q(0)=0, Q(0)=0 with S(0) nonzero:', *counts)

    # The ordinary reduction has r a unit, hence Q(0)=0. In the first
    # branch (1+ell)(i-ell)=0 forces LI. In the second branch
    # (1+ell)(n-ell)=0 forces LN, hence LH although H=t^2.
    print('Reduced S(0)=0: the two ordinary ideals of v3.112.')
    ideals(False)
    print('Reduced S(0) nonzero: the third ideal of v3.112.')
    ideals(True)


def exceptional():
    # Coefficients in y below encode first-order residue identities, not
    # an assumption that y=L(0) is a uniformizer. Variables U,c are units.
    t,y,c,U,b = symbols('t y c U b')
    R,j2,D,i1 = symbols('R j2 D i1')
    # k1 and r H0=lambda y at pole orders 2d and d, respectively.
    k = -2*R**2-j2*c
    endpoint = R*U+j2
    assert expand(k+c*endpoint-R*(c*U-2*R)) == 0
    sol = {R:c*U/2, j2:-c*U**2/2}
    assert not expand(k.subs(sol)) and not expand(endpoint.subs(sol))
    R, j2 = sol[R], sol[j2]
    # J(0)y=-a F(0) and pP(1)=J(1) imply j2 D=-(2-U).
    # In k2 divide by j then compare coefficients of y.
    assert expand(2*(1+D*y)-(2+i1*y)).coeff(y,1) == 2*D-i1
    D = 2*(2-U)/(c*U**2)
    assert cancel(j2*D+(2-U)) == 0
    Z, V = -R*(3-2*c), b*R

    def first(expr):
        return expand(expr).coeff(y,1)

    K = t-1
    A, B = K, t-b*y
    I, L = t*t+2*D*y*t, (t-c)*(t-y/c)
    N, O = K*(t-Z*y), (t-c)*(t-V*y/c)
    n, o, ell = [expand(g).coeff(t,1) for g in (N,O,L)]
    Vlin = t-ell-2*(n-o)-2  # Vlin denotes the linear residual, not the scalar V.
    e1 = D+(V-1)/c
    e2 = b+Z+3*D
    e3 = 1+2*c*Z-2*V
    e4 = 2*U*D-b*(2-U)-U/R+2*Z
    assert cancel(first((1+D*y)*L.subs(t,1)-O.subs(t,1))-(1-c)*e1) == 0
    assert cancel(first(A*I*O-B*L*N)-K*t*t*(t-c)*(e2-e1)) == 0
    assert cancel(c*first(Vlin.subs(t,c))-e3) == 0
    # In [t](HI+BFG-KNQ), factors at a vanishing coefficient
    # require only the other factor's residue. In particular BFG
    # contributes -b*(2-U), as B=t-b*y to this order.
    h,f = symbols('h f')
    H, F, Q = t**2+h*t+U, t**2+f*t+2-U, 2*t+(U/R)*y
    assert cancel(first(H*I+B*F*t-K*N*Q).coeff(t,1)-e4) == 0

    # z0=2V=Ubc. All the four numerators, after clearing denominators,
    # are used in a separate Groebner check below.
    z0 = symbols('z0')
    a1 = U**2*z0-2*U**2-4*U+8
    a2 = U**2*(z0-1)+2*U*z0-12*U+24
    a3 = 2*(U-1)*z0-7*U+8
    scaled = [2*c*U**2*e1, 2*c*U**2*e2-U**2*e3, c*U*e4-U*e3]
    assert all(cancel(g-a.subs(z0,2*V))==0 for g,a in zip(scaled,(a1,a2,a3)))
    d = expand(a2-a1)
    assert expand(d-(U**2+2*U*z0-8*U+16)) == 0
    g = expand(U*d-2*a1)
    h = expand((U-1)*d-U*a3)
    assert g == U**3-4*U**2+24*U-16
    assert h == U**3-2*U**2+16*U-16
    assert expand(h-g-2*U*(U-4)) == 0
    assert g.subs(U,0) == -16 and g.subs(U,4) == 80
    nums = [cancel(eq).as_numer_denom()[0] for eq in (e1,e2,e3,e4)]
    basis = groebner(nums,b,U,c,domain=QQ,order='grevlex')
    assert list(basis) == [1]
    print('Exceptional: R=cU/2, j2=-cU^2/2, D=2(2-U)/(cU^2).')
    print('Exceptional: four first-order identities, two cubics, Groebner basis [1].')


if __name__ == '__main__':
    ordinary(*graph())
    exceptional()
    print('Stationary L: both exclusions verified.')
