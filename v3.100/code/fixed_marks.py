"""Check the two divided interpolation tests and three local determinants.
All signs are recomputed from the signed words in the endpoint table.
"""
import limit
import csv
from collections import Counter
from itertools import combinations
from math import prod
from pathlib import Path
from sympy import Matrix, expand, symbols

TABLE = Path(__file__).resolve().parents[1] / 'results' / 'endpoints.tsv'
PAIRS = dict(zip('FGHIJKLMNO', combinations(range(1, 6), 2)))
DEG = {p: 1 if p in 'GKM' else 2 for p in PAIRS}
BLOCK = {p: set(range(1, 6))-set(ij) if 5 in ij else set(ij)
         for p, ij in PAIRS.items()}


def factors(labels, omitted):
    # Away from the omitted mark, beta_bar * sum(F_i) - alpha_bar
    # contains P when exactly one selected label lies on its nonzero side.
    return ''.join(p for p, block in BLOCK.items()
                   if p != omitted and len(block & set(labels)) == 1)


def divided_tests():
    A, B, F, G, H, I, J, K, L, N, O = symbols('A B F G H I J K L N O')
    affine = dict(zip(PAIRS, (F, G, H, I, J, K, L, 1, N, O)))
    x, y, z, w, beta, alpha, m, v = symbols('x y z w beta alpha m v')
    vals = (0, x, y, z, w, 0)
    forms = {w: A*B*F*G*J*O, z: A*B*F*H*K*N}
    tests = [('G', (2, 4), 'FHJLMO', 'FIJKNO', F*J*O, G, H*L, I*K*N),
             ('K', (1, 3), 'FHIJMN', 'FGHLNO', F*H*N, K, I*J, G*L*O)]
    for mark, pair, both, one, unit, point, left, right in tests:
        i, j = pair
        assert BLOCK[mark].isdisjoint(pair)
        assert factors(pair, mark) == both
        assert factors((i,), mark) == one
        for names in (both, one):
            assert sum(DEG[p] for p in names) == 11
        # At the omitted mark beta and alpha vanish. After dividing by
        # the corresponding linear form, the new degrees are 2 and 11.
        Wpair = beta*(vals[i]+vals[j])-alpha
        Wone = beta*vals[i]-alpha
        assert expand(Wpair-Wone-beta*vals[j]) == 0
        # Wpair = m * product(both), Wone = -v * product(one).
        p = prod(affine[k] for k in both)
        q = prod(affine[k] for k in one)
        assert p == unit*left and q == unit*right
        assert forms[vals[j]] == unit*A*B*point
        raw = m*p + v*q - beta*forms[vals[j]]
        divided = m*left + v*right - beta*A*B*point
        assert expand(raw-unit*divided) == 0
        print(mark, 'products', both, one, 'degrees 11, 11. Divided identity verified.')


def sign_tests(path=TABLE):
    marks, quads = 'AGKB', 'FHIJLNO'
    expected = {'AGKB': ('+-', 54), 'BAGK': ('-+', 10),
                'GKBA': ('-+', 10), 'ABGK': ('-+', 2),
                'BGKA': ('+-', 2), 'GKAB': ('-+', 2)}
    counts, seen = Counter(), set()
    symbol = {-1: '-', 1: '+'}
    with path.open(encoding='ascii', newline='') as stream:
        for i, row in enumerate(csv.DictReader(stream, delimiter='\t'), 1):
            word = row['word']
            assert int(row['row']) == i and word not in seen
            seen.add(word)
            raw = word.upper()
            assert set(raw) <= set(marks+quads+'M')
            assert all(raw.count(p) == 1 for p in marks+'M')
            assert all(raw.count(p) in (0, 2) for p in quads)
            cut = raw.index('M')
            chart = raw[cut+1:] + raw[:cut]
            if chart.index('K') < chart.index('G'):
                chart = chart[::-1]
            order = ''.join(c for c in chart if c in marks)
            assert (chart, order) == (row['chart'], row['order'])
            # Scan from the left. Monic quadratics start positive and
            # monic linear forms start negative. Even roots cause no flip.
            signs = {p: 1 for p in quads}
            signs.update({'G': -1, 'K': -1})
            at = {}
            for letter in chart:
                if letter in marks:
                    at[letter] = signs.copy()
                    for p in quads:
                        assert symbol[signs[p]] == row[p+'_'+letter]
                if letter in signs:
                    signs[letter] *= -1
            assert set(signs.values()) == {1}

            def s(mark, names):
                return prod(at[mark][p] for p in names)

            assert symbol[s('G', 'JNHL')] == row['C_G']
            assert symbol[s('K', 'HOIJ')] == row['C_K']
            # Record -IKN/(HL) and -GLO/(IJ) at a,b. The two products
            # in each 2 by 2 determinant have opposite signs.
            pairs = []
            for left, right in [('HL', 'IKN'), ('IJ', 'GLO')]:
                pair = ''.join(symbol[-s(p, right)*s(p, left)] for p in 'AB')
                assert pair[0] != pair[1]
                assert s('A', left)*s('B', right) == -s('A', right)*s('B', left)
                pairs.append(pair)
            assert pairs == [expected[order][0]]*2
            counts[order] += 1
    assert len(seen) == 80
    assert counts == {order: n for order, (_, n) in expected.items()}
    print('80 distinct words. All 2240 quadratic signs and both endpoint tests verified.')
    for order, (pair, n) in expected.items():
        print(order, 'G test', pair, 'K test', pair, 'orders', n)


def local_marks():
    # Here h and c stand for rho and gamma in (32). Write F=c*e+h*T+h^2*U+...
    # Expand the three columns F,F',delta F along e,T,U,delta T,delta U.
    # Only terms up to order one in the three-column wedge are needed.
    h, c, dc = symbols('h c dc')
    columns = Matrix([[c, 0, dc], [h, 1, 0], [h**2, 2*h, 0],
                      [0, 0, h], [0, 0, h**2]])
    for triple in combinations(range(5), 3):
        minor = expand(columns[list(triple), :].det())
        assert minor.coeff(h, 0) == 0
        assert minor.coeff(h, 1) == (c if triple == (0, 1, 3) else 0)
    T = Matrix([*symbols('T1:5'), 0])
    dT = Matrix([*symbols('d1:5'), 0])
    for mark, orientation in [('G', -1), ('K', -1), ('M', 1)]:
        a, b = sorted(k-1 for k in BLOCK[mark])
        i, j = sorted(set(range(4))-{a, b})
        e = Matrix([int(k in (a, b)) for k in range(5)])
        eT = e.multiply_elementwise(T)
        determinant = Matrix.hstack(Matrix.ones(5, 1), e, T, dT, eT).det()
        cross = T[i]*dT[j] - T[j]*dT[i]
        assert expand(determinant-orientation*(T[b]-T[a])*cross) == 0
        # Signs are for local columns. Changing source chart can add
        # an overall sign. No division by a slope difference is used.
        assert expand(determinant.subs(T[b], T[a])) == 0
        slope = symbols('slope')
        assert expand(determinant.subs({dT[i]: slope*T[i], dT[j]: slope*T[j]})) == 0
        print(mark, 'local determinant verified. Complementary labels', i+1, j+1,
              'orientation', orientation)


if __name__ == '__main__':
    divided_tests()
    sign_tests()
    local_marks()
