"""Check both planes and the polynomial identities of the center conic."""
from pathlib import Path
from csv import DictReader
from runpy import run_path
from sympy import Matrix, Rational, symbols, expand, diff, cancel

code = Path(__file__).resolve().parent
run_path(str(code / 'limit.py'))
with (code.parent / 'data' / 'seven179.tsv').open(encoding='ascii') as f:
    rows = {int(r['id']): r for r in DictReader(f, delimiter='\t')}

def direction(s):
    return Matrix([int(i in s)-int(j in s) for i,j in zip('1234','2345')])

for row_id, a,b,P,Q,R,S,x,y in (
        (47,'13','23','14','15','34','35','24','25'),
        (48,'15','25','13','14','35','23','45','24'),
        (49,'13','23','14','15','25','24','35','34')):
    row = rows[row_id]
    assert (row['a'],row['b'],row['k'],row['simple'],row['bound']) == (a,b,'1','2,12','7')
    assert set(row['observed'].split(',')) == {'1',P,Q,R,S}
    labels = '1 2 3 4 5 12 13 14 15 23 24 25 34 35 45'.split()
    wt = dict(zip(labels,map(int,row['profile'])))
    assert {k for k in wt if wt[k]==2} == {a,b,'1',P,Q,R,S}
    assert {k for k in wt if wt[k]==1} == {'2','12',x,y}
    assert sum(wt.values()) == 18
    M = Matrix.hstack(direction('1'),direction(P),direction(b),-direction(a)).inv()
    coords = {s:M*direction(s) for s in labels}
    for k,c in zip(('1','2','12'),(0,1,Rational(1,2))):
        v = coords[k]
        assert v[0] and v/v[0] == Matrix([1,0,c,c])
    for k,r,l in ((P,0,0),(Q,1,0),(R,0,-1),(S,1,1),(x,1,1),(y,0,-1)):
        X,Y,Z,W = coords[k]
        assert Y and (Z/Y,W/Y) == (r,l)
    for w in (0,1):
        hits = {k for k,(X,Y,Z,W) in coords.items() if wt[k] and Z-W-w*Y==0}
        assert hits == {'1','2','12'} | ({Q,R,y} if w else {P,S,x})
        assert sum(wt[k] for k in hits)==9
    print('ID',row_id,'coordinates and both nine-order planes verified.')

P,Q,R,S,E,F,rho,tau = symbols('P Q R S E F rho tau')
L = P*R*E-Q*S*F
M = rho*P*S*F-tau*Q*R*E
assert expand(rho*P*L+Q*M-R*E*(rho*P**2-tau*Q**2)) == 0
a,b,c,d,A,T,D,p,q,u,v,t,z = symbols('a b c d A T D p q u v t z')
delta = a*d-b*c
sigma = a*d+b*c
P = a*t**2+b*z**2
Q = c*t**2+d*z**2
def conic(x,y,w):
    return 2*a*c*w**2+sigma*(y**2-2*x*w)+2*b*d*x**2
P1,Q1 = P.subs({t:p,z:1}),Q.subs({t:p,z:1})
P2,Q2 = P.subs({t:q,z:1}),Q.subs({t:q,z:1})
polar = conic(1,-p-q,p*q)
assert expand(polar-P1*Q2-P2*Q1)==0
divided = cancel(((P1*Q2)**2-(P2*Q1)**2)/(p-q))
assert expand(divided-delta*(p+q)*polar)==0
assert expand(divided.subs(q,p)-diff(P1**2,p)*Q1**2+P1**2*diff(Q1**2,p))==0
co = conic(a*u**2+A*u*v+c*v**2,T*u*v,b*u**2+D*u*v+d*v**2).expand().as_poly(u,v)
assert expand(co.nth(3,1)-2*delta*(b*A-a*D)) == 0
assert expand(co.nth(1,3)-2*delta*(c*D-d*A)) == 0
assert expand(co.nth(2,2).subs({A:0,D:0})-sigma*T**2+2*delta**2)==0
print('Square congruence, polar equation, derivative and conic coefficients verified.')

e,f,E1,E2,F0,F1 = symbols('e f E1 E2 F0 F1')
B = P*u**2+T*t*z*u*v+Q*v**2
E = u*(e*u**2+E1*u*v+E2*v**2)
F = v*(F0*u**2+F1*u*v+f*v**2)
U = R*e*u-S*f*v
poly = (P*R*E-Q*S*F-B*U).expand().as_poly(u,v)
assert set(poly.monoms())=={(2,1),(1,2)}
assert expand(poly.nth(2,1)-R*(P*E1-T*t*z*e)+S*(Q*F0-P*f))==0
assert expand(poly.nth(1,2)-R*(P*E2-Q*e)+S*(Q*F1-T*t*z*f))==0
g,h,i,j = symbols('g h i j')
I,J = g*t+h*z,i*t+j*z
def obstruction(x,y,W):
    poly = W.expand().as_poly(t,z)
    return (x*poly.nth(1,2)-y*poly.nth(3,0),x*poly.nth(0,3)-y*poly.nth(2,1))
values = obstruction(a,b,Q*I-T*t*z*J)+obstruction(c,d,P*J-T*t*z*I)
expected = (delta*g-a*T*j,delta*h+b*T*i,-delta*i-c*T*h,-delta*j+d*T*g)
assert all(expand(x-y)==0 for x,y in zip(values,expected))
M = Matrix(values).jacobian([g,h,i,j])
assert cancel(M.det().expand().subs(T**4,4*delta**4/sigma**2).subs(T**2,2*delta**2/sigma)+delta**6/sigma**2)==0
print('Mixed coefficients and both systems verified. Combined determinant -d^6/n^2.')
