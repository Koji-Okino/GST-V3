"""Exact contrast, sign and inequality identities for the LN order."""
import limit
from itertools import product
from math import gcd
import sympy as sp

blocks = dict(zip('ABFGHIJKLMNO', '1 2 12 13 14 15 23 24 25 34 35 45'.split()))
quadratic = 'FHIJLNO'
rows = [v for v in product(range(-2, 3), repeat=5)
        if sum(v) == 0 and gcd(*v) == 1 and v > tuple(-a for a in v)]
assert len(rows) == 165


def b(j, letter):
    return sum(rows[j][int(i)-1] for i in blocks[letter])


def invisible(j):
    return ''.join(letter for letter in blocks if not b(j, letter))


def degree(j):
    return 9-sum(1+(letter in quadratic) for letter in invisible(j))


def equal(lhs, rhs):
    assert sp.cancel(lhs-rhs) == 0


def check_rows():
    data = {0: ('ABFGJO', -1, 0), 2: ('ABFILM', 0, 0), 3: ('ABFHKN', -1, 0),
            11: ('AJKNO', 2, 1), 12: ('AHIJO', 1, 0), 13: ('AJLMO', 0, 1),
            16: ('AGIKN', 1, 2), 61: ('FIKO', -2, 2), 65: ('FIJN', -2, 1),
            75: ('BGHNO', 1, 1)}
    for j, expected in data.items():
        assert (invisible(j), b(j, 'L'), degree(j)) == expected
    for j, p, q, sign in ((2, 3, 0, -1), (11, 12, 0, -1),
                           (13, 12, 0, 1), (16, 12, 2, 1)):
        assert all(a == x+sign*y for a, x, y in zip(rows[j], rows[p], rows[q]))
    assert b(13, 'M') == 0
    print('Ten invisible lists, pole coefficients, degrees and four vector identities verified.')

    word = 'AlGkNbM'
    cut = word.index('l')
    marks = word[cut+1:] + word[:cut].swapcase()
    assert marks == 'GkNbMa'
    for j, expected in {11: ['GB'], 61: ['NB', 'MA'], 65: ['MA'], 75: ['AL']}.items():
        start = -b(j, 'L')
        seq = [('L', start)]
        sign = 1
        for letter in marks:
            c = letter.upper()
            if c in invisible(j):
                sign *= (-1)**(1+(c in quadratic))
            else:
                seq.append((c, sign*b(j, c)*(-1)**letter.islower()))
        seq.append(('L', start*(-1)**degree(j)))
        forced = [c+d for (c, v), (d, w) in zip(seq, seq[1:]) if v*w < 0]
        assert forced == expected and len(forced) == degree(j)
    print('All residual roots in rows 11, 61, 65 and 75 lie in the stated open intervals.')


def check_sums():
    x = {v: sp.Symbol(v) for v in blocks}
    x['N'] = 0
    A, B, G, K, M, h, i = (x[v] for v in 'ABGKMHI')
    S, y, z61, z65, z75 = sp.symbols('S y z61 z65 z75')
    residuals = {0: 0, 3: 0, 11: y, 12: 0, 61: z61, 65: z65, 75: z75}
    eqs = [sum(x[v] for v in invisible(j))+z-S for j, z in residuals.items()]
    targets = [i+h-K-y, z75+z65-2*A+G-h-K,
               3*h+2*A+2*B+G-2*K-2*y-z61-z65]
    variables = sorted(set.union(*(e.free_symbols for e in eqs+targets)), key=str)
    def rank(expr):
        mat, rhs = sp.linear_eq_to_matrix(expr, variables)
        return mat.row_join(rhs).rank()
    assert rank(eqs) == rank(eqs+targets)
    equal(z65-M+z75-A-((A-M)+h-G+K), targets[1])
    equal(-B-G+2*K+2*y-3*h, (A+B-z61)+(A-z65)-targets[2])
    print('Seven common-sum equations imply the three required identities.')


def check_contrasts():
    X, A, B, G, K, M, y, C = sp.symbols('X A B G K M y C')
    F, H, I, J, O, U = sp.symbols('F H I J O U')
    x = dict(zip('ABFGHIJKLMNO', (X-A, X-B, F, X-G, H, I, J, X-K, 1, X-M, X**2, O)))
    def inv(j):
        return sp.prod(x[v] for v in invisible(j))
    residual = {0: 1, 3: 1, 11: X-y, 12: 1, 16: U}
    p = {j: b(j, 'L')*inv(j)*v for j, v in residual.items()}
    p[2] = C*inv(2)
    p2 = (X-G)*J*O-H*(X-K)*X**2-C*I*(X-M)
    p11 = H*I+(X-B)*(X-G)*F-2*(X-K)*X**2*(X-y)
    p16 = (X-G)*(X-K)*X**2*U-H*J*O-C*(X-B)*F*(X-M)
    equal(p[3]-p[0]-p[2], (X-A)*(X-B)*F*p2)
    equal(p[12]-p[0]-p[11], (X-A)*J*O*p11)
    equal(p[16]-p[12]-p[2], (X-A)*I*p16)
    identity = (X-G)**2*U-H**2-2*C*(X-M)*(X-y)
    equal((X-K)*X**2*identity, (X-G)*p16+H*p2+C*(X-M)*p11)
    p13 = sp.cancel((p[12]+p[0])/((X-A)*J*O))
    equal((p13+p11).subs(X, M), 2*(H*I-M**2*(M-K)*(M-y)))
    equal(p11.subs(X, G), H*I-2*G**2*(G-K)*(G-y))
    h, v, u = sp.symbols('h v u')
    poly = (X-G)**2*(X**2-u*X+v)-(X**2-h*X+H)**2-2*C*(X-M)*(X-y)
    val = poly.subs(X, G)
    deriv = sp.diff(poly, X).subs(X, G)
    hg = G**2-h*G+H
    equal((M+y-2*G)*val+(M-G)*(y-G)*deriv,
          hg*(2*(h-2*G)*(M-G)*(y-G)-(M+y-2*G)*hg))
    print('Elimination of JO and F, the identity for U16, and evaluations at G and M verified.')

    top, bottom = (0, 3, 12, 16), (65, 65, 75, 75)
    def ratio(j):
        return sp.Rational(b(j, 'M'), b(j, 'L'))
    assert sp.prod(map(ratio, top)) == sp.prod(map(ratio, bottom)) == 1
    D, t, w = sp.symbols('D t w')
    value = sp.prod(inv(j) for j in top)*U/(sp.prod(inv(j) for j in bottom)*t**2*(D+w)**2)
    equal(value.subs({X: M, A: D+M}), D**4*(M-K)**2*U/(M**4*t**2*(D+w)**2))
    equal(D**2-t*(D+w), (D-t)**2+t*(D-t-w))
    equal(M-M**2/(M-K), -M*K/(M-K))
    print('The quotient at M and the inequalities giving h > G verified.')


def check_bounds():
    # Here G = -1, K = -k, l = 1-k, q = y+1, d = h+2, r = q/(M+1).
    M, h, y, k, s, d, q, l, r = sp.symbols('M h y k s d q l r')
    equal((d-q-l).subs({d: h+2, q: y+1, l: 1-k}), h+k-y)
    # At G, H(G)=2dq/(1+r), H(G)I(G)=2lq.
    equal((2*d*q/(1+r))*(l*(1+r)/d), 2*l*q)
    equal((2*(h+2)*(y+1)*(M+1)/(y+M+2)).subs({h: d-2, y: q-1}),
          (2*d*q/(1+r)).subs(r, q/(M+1)))
    equal(1-s/d-l*(1+r)/d, ((d-s-l)-l*r)/d)
    equal(q-l*q/(M+1), q*(M+1-l)/(M+1))
    equal(1-s/d-(1-s/2)**2, s*(1-1/d-s/4))
    # For h<=0, s>0 and s-h=k-y. Use the positive square-root factors.
    equal(((M-h/2)*(M+s/2)-M*(M+(k-y)/2)).subs(s, h+k-y), -h*(h+k-y)/4)
    equal((M+(k-y)/2)**2-(M+k)*(M-y), (k+y)**2/4)
    # For h>0, i = -s < y-k gives I(M) > (M+k)(M-y).
    equal((M+s/2-M-(k-y)/2).subs(s, h+k-y), h/2)
    equal((2*q+2*l-3*(d-1)).subs({q: y+1, l: 1-k, d: h+2}), 1+2*y-2*k-3*h)
    # 3(d-1)<2(q+l)-B implies q>1/2 and 2-s>1+(d-1)/2.
    equal((2-s-1-(d-1)/2).subs(s, d-q-l), (2*(q+l)-3*(d-1))/2)
    equal(2*d*q/(1+r)+(M+1)*(M+1-d),
          (M+1)*(M+1-d*(1-r)/(1+r))+2*d*(q-r*(M+1))/(1+r))
    hm = (M+1)*(M+1-d*(1-r)/(1+r))
    equal(M**2-hm, (M+1)*((1-r)*d/(1+r)-2+1/(M+1)))
    equal((2-r/q)/(1-r)-2, r*(2*q-1)/(q*(1-r)))
    equal(sp.Rational(9,4)-2, sp.Rational(1,4))
    print('Both sign cases for h, the square comparisons and the final strict contradiction verified.')


if __name__ == '__main__':
    check_rows()
    check_sums()
    check_contrasts()
    check_bounds()
