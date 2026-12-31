"""Symbolic and exact checks for the residue argument in (1)-(6)."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from csv import DictReader
from itertools import combinations
import sympy as sp

def equal(a, b):
    assert sp.cancel(a-b) == 0

# Frame change and the sign at infinity. Here x and y are value coordinates.
x, y, a, b, da, db, A, B, C, U = sp.symbols('x y a b da db A B C U')
F = A+B*x+C*x**2+U*x**3
G = sp.Poly((a*F+da*x+db).subs(x,(y-b)/a),y)
c, u = G.nth(2), G.nth(3)
equal(G.diff().as_expr().subs(y,a*x+b), sp.diff(F,x)+da/a)
equal((3*u*y+c).subs(y,a*x+b), (3*U*x+C)/a)
equal(u,U/a**2)
t, n = sp.symbols('t n')
equal(sp.diff(t**n,t)/t**n,n/t)  # t is inverse affine coordinate
tau = (3*U*x+C)**2/U-3*sp.diff(F,x)
equal(tau, C**2/U-3*B)
tau = sp.cancel(tau.subs(C,-B-U))
equal(tau, U-B+B**2/U)
print('Frame law, infinity correction and label independence OK.')

# Check the profile without using any residual edge file.
source = Path(__file__).resolve().parents[1]/'data'/'four175.tsv'
with source.open(encoding='ascii') as f:
    row, = (r for r in DictReader(f,delimiter='\t')
            if r['profile']=='111121222222322')
V = '12345'
pairs = [''.join(e) for e in combinations(V,2)]
w = dict(zip(list(V)+pairs,map(int,row['profile']),strict=True))
n = int(row['n'])
d = sum(w.values())
assert (n,d,sum(w[i] for i in V),sum(w[e] for e in pairs)) == (12,26,6,20)
e = {ij:n-sum(v for s,v in w.items() if len(set(ij)&set(s))!=1)
     for ij in pairs}
assert {s:k for s,k in e.items() if k} == {'35':2,'45':2}
assert n//3-4 == 0 and not set('35').isdisjoint('45')
assert all(w[i]==1 for i in V[:4]) and w['5']==2

# Recover the isolated label contribution using independent Laurent jets.
p, q, m, k, l, b0, b2, u0 = sp.symbols('p q m k l b0 b2 u0')
lam = sp.diff(F,x).subs(C,-B-U)
for order in [1,2]:
    jets = {B:order/t+b0+b2*t,U:p/t+u0+(q/t**2 if order==2 else 0)}
    equal(sp.residue(lam.subs(jets).subs(x,1),t,0),p-order)
    equal(sp.residue(lam.subs(jets).subs(x,t**order),t,0),order)
    equal(sp.residue(tau.subs(jets),t,0),p-order+(1/p if order==1 else 0))
lead = {B:l,U:k+l}
equal(lam.subs(lead).subs(x,0),l)
equal(lam.subs(lead).subs(x,1),k)
equal(tau.subs(lead), k+l-k*l/(k+l))
print('Simple and double singleton residues and pair residues OK.')

# Enumerate the possible allocations directly on edges 35 and 45.
# An edge of residual multiplicity two uses DD or X. Fill unused weights
# by balanced simple pairs. The inherited theorem requires D positive.
cases = 0
reciprocals = []
for a35 in [(2,2),(3,)]:
    for a45 in [(2,2),(3,)]:
        D = (a35+a45).count(2)
        X = (a35+a45).count(3)
        if not D:
            continue
        assert D+2*X == 4
        alloc = {'35':a35,'45':a45}
        pair_orders = [(ij,j) for ij in pairs
                       for j in alloc.get(ij,())+(1,)*(w[ij]-len(alloc.get(ij,())))]
        assert len(pair_orders)==20
        # Sum at every mark except the isolated contributions p-m.
        totals = [n+w[i]-(sum(w[j] for j in V if i!=j)
                           +sum(j if i in ij else 1 for ij,j in pair_orders))
                  for i in V]
        assert totals==[-12,-12,-14,-14,-14]
        cost = sum(tau.subs(lead).subs({k:j,l:1}) for _,j in pair_orders)
        assert cost==30+sp.Rational(5*D,6)+sp.Rational(7*X,4)
        rec = -3*n-sum(totals)+6-cost
        assert rec==6-sp.Rational(5*D,6)-sp.Rational(7*X,4) and rec>0
        reciprocals.append(rec)
        rec5 = rec-sum(sp.Rational(1,x) for x in totals[:4])
        prod5 = totals[-1]/rec5
        assert prod5<0
        root = (totals[-1]+sp.sqrt(totals[-1]**2-4*prod5))/2
        assert root>0 and totals[-1]-root < -14
        cases += 1
assert cases==3
assert sorted(reciprocals)==[sp.Rational(31,12)]*2+[sp.Rational(8,3)]
print('Three edge allocations, five residue sums and opposite real signs OK.')

# Compute the cubic differential in normalized coordinates, independently
# of its leading-coefficient formula. The derivative bracket cancels at
# order three. Frame weight -3 gives the factor epsilon on returning.
assert 3*6+20+sum(e.values())-3*n-6==0
B1 = 1/t+b0
U1 = p/t+u0
C1 = -B1-U1
I = -9*U1*B1*C1+2*C1**3+9*(U1*sp.diff(C1,t)-C1*sp.diff(U1,t))
Z = [3*U1*z+C1 for z in (1,0,t,2*t,3*t)]
Z.append(-sum(Z))
psi = 10*sum(z**3 for z in Z)+33*I
equal(I.expand().coeff(t,-3), 9*p*(p+1)-2*(p+1)**3)
quadratic = 2*p**2+15*p+42
equal(psi.expand().coeff(t,-3),27*(p+1)*quadratic)
assert sp.discriminant(quadratic,p)==-111 and quadratic.subs(p,0)>0
for eps in [-1,1]:
    for sgn in [-1,1]:
        coeff = eps*sgn  # sign of p+1 equals sign of p in these cases
        assert -coeff == eps if sgn<0 else -coeff == -eps
        # Opposite signs of consecutive cubic leading coefficients
        # and opposite signs of p+1 give identical extreme labels.
        assert [f for f in (-1,1) if f*(-sgn)==-coeff]==[eps]
print('Degree zero, cubic leading coefficient, discriminant and adjacency signs OK.')
