"""Exact checks for the eight orders of 111002211222220 without a 23."""
from itertools import combinations
from pathlib import Path
import sys
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions")
path = (Path(sys.argv[1]) if len(sys.argv) > 1 else
        Path(__file__).resolve().parents[1] / "data" / "survivors.txt")
labels = '12345'
edges = [''.join(e) for e in combinations(labels, 2)]
splits = list(labels) + edges
profile = '111002211222220'
weights = dict(zip(splits, map(int, profile)))

def forces(e):
    return {t for t in splits if weights[t] and len(set(e) & set(t)) != 1}

residual = {e: 9 - sum(weights[t] for t in forces(e)) for e in edges}
assert ''.join(map(str, residual.values())) == '2200400000'
for i in '123':
    j, k = '123'.replace(i, '')
    assert forces(i+'4') - forces(i+'5') == {i+'4', j+'5', k+'5'}
    assert forces(i+'5') - forces(i+'4') == {i+'5', j+'4', k+'4'}
    assert j+k in forces('45') and j+k in forces(j+k)

def exchange(t, pair):
    return ''.join(sorted(t.translate(str.maketrans(pair, pair[::-1]))))

for pair in ('23', '45'):
    for vec in (weights, residual):
        assert all(vec[exchange(t, pair)] == vec[t] for t in vec)

orders = [w for p, w in map(str.split, path.read_text().splitlines()) if p == profile]
assert len(orders) == 128
orders = [w for w in orders if 'J' not in w.upper()]
assert len(orders) == len(set(orders)) == 8
for word in orders:
    seq = [splits[ord(c.upper())-65] for c in word]
    assert seq[0] == '1'
    if '1' not in next(t for t in seq if len(t) == 2):
        seq = seq[:1] + seq[:0:-1]
    if '13' in seq:
        seq = [exchange(t, '23') for t in seq]
    if seq.index('15') < seq.index('14'):
        seq = [exchange(t, '45') for t in seq]
    pos = seq.index('15')
    assert seq[pos+1:] + seq[:pos] == '34 12 35 3 34 1 14 35 12 2'.split()
print("All eight orders without 23 give the same unsigned order.")

def zero(expression):
    assert sp.cancel(expression) == 0, expression

x, y, u, z = sp.symbols('x y u z')
zero((x-u)*(y-z)-(x-z)*(y-u)-(x-y)*(u-z))
v, w, s, H, rho = sp.symbols('v w s H rho', real=True)
I = sp.I
zet = -1+I*v
q = 1+w
m = (1-w)/q
h = H*v/(rho*q)
P = (2*v-H*m/rho)*s**2 + 2*(v-H/rho)*s - H*q/rho
Q = s**2 + 2*(1-h)*s + 1-w-2*h*q
c = rho*zet
e = -I*H*sp.conjugate(zet)**2/q
zero((rho**3*(P+I*s*Q)-I*(rho*s-c)**2*(rho*s-e)).subs(w, v**2))
zero(Q.subs(s, -q)-w*(w-1))
point = -sp.Rational(2, 3)
zero(P.subs(s, point) + 4*v/9 + H*(1+2*w+9*w*w)/(9*rho*q))
zero(P.diff(s).subs(s, point) + 2*v/3 + H*(2-4*m/3)/rho)
zero(Q.subs(s, 2*(h-1)-s)-Q)
print("The determinant, cubic expansion and reflection identities hold.")

a, b, g = sp.symbols('a b g', real=True)
L = (s+a)**2*(s+g)
M = (s-b)**2*(a*a*g/b**2-s)
N = sp.cancel(b*b*(L+M))
D = sp.cancel(b*b*(L-M)/s)
assert sp.degree(N, s) <= 2 and sp.degree(D, s) == 2
zero(N+s*D-2*b*b*L)
zero(N-s*D-2*b*b*M)
A, B = a-b, a*b
E0 = -A**3+4*A**2-6*q*A+4*q**2+(4-2*A-4*w)*B
E1 = A**2*(q**2-A**2*w)+2*B**3+(A**2-4*A+12-12*w)*B**2+(2*q**2+4*A*q-8*A**2*w)*B
E2 = q*A**3+4*B**3+(6*A+4-4*w)*B**2+(4*A**2+2*A*q)*B
value = sp.expand(N.subs(s, zet)*D.subs(s, sp.conjugate(zet))).as_real_imag()[0]
zero(value - (b**4*(a+b)*E0 + 2*b**2*g*E1 + (a+b)*g**2*E2).subs(w, v**2))
zero(-A**3+4*A**2-6*A+4-(2-A)*(A**2-2*A+2))
r, n = sp.symbols('r n')
c0 = 2*q**4*(w**2-4*w+8)
zero(E1.subs({a:q,b:q}) - c0)
for expr in (E1-c0, E2):
    poly = sp.Poly(expr.subs({a:q+r,b:q+r+n}), r, n, w)
    assert min(poly.coeffs()) >= 0
print("The two tangencies, real-part identity and coefficient signs hold.")
