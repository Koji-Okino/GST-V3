"""Coordinate and cancellation identities for the two cubic graphs."""
from csv import DictReader
from pathlib import Path
from runpy import run_path
from sympy import Matrix, Rational as rat, expand, symbols

code = Path(__file__).resolve().parent
run_path(str(code / 'limit.py'))
with (code.parent / 'data' / 'seven179.tsv').open(encoding='ascii') as f:
    rows = {int(r['id']): r for r in DictReader(f, delimiter='\t')}

# Adjacent differences annihilate common translations.
def direction(s):
    return Matrix([int(i in s) - int(j in s) for i, j in zip('1234', '2345')])

for i, a, b, P, Q, R, S, scale, c, cp in (
        (13, '14', '15', '12', '13', '34', '25', 2, -rat(1,2), rat(1,2)),
        (16, '12', '13', '14', '15', '25', '34', -1, -1, -rat(1,2))):
    row = rows[i]
    assert (row['profile'], row['a'], row['b'], row['k'], row['simple']) == (
        '100002222112212', a, b, '45', '1,23')
    assert row['bound']=='7' and set(row['observed'].split(','))=={P,Q,R,S,'45'}
    T = Matrix.hstack(*map(direction, ('45', P, b, a)))
    for label, vector in (
            ('1', (1,0,c,c)), ('23', (1,0,cp,cp)),
            (P, (0,1,0,0)), (Q, (3,1,1+3*c,1+3*c)),
            (R, (1,1,1+c,c)), (S, (2,1,1+2*c,2*c))):
        x,y,z,w = vector
        image = T*Matrix([rat(x,scale),y,z,w])
        assert image != Matrix.zeros(4,1)
        assert Matrix.hstack(image,direction(label)).rank() == 1
    print('ID', i, 'coordinates verified, c =', c, 'and second height =', cp)

# Eliminate the second septic from the two tests on the graph.
l,m,lp,mp,J,Jp = symbols('l m lp mp J Jp')
Bdelta,Adelta = l*J-lp*Jp, m*J-mp*Jp
assert expand(mp*Bdelta-lp*Adelta-(mp*l-lp*m)*J)==0
# On C, the second row is r times the first. Test the linear combination
# of the two record congruences before cancellation in the local ring.
P,Q,R,S,u,v,L,r = symbols('P Q R S u v L r')
U = Q*m*u-P*l*v
assert expand(r*m*(Q*R*S*u*L)-r*l*(P*R*S*v*L)-r*R*S*U*L)==0
# A fixed parameter quadratic times a source factor has coefficient rank <=1.
d0,d1,d2,w0,w1 = symbols('d0 d1 d2 w0 w1')
M = Matrix([w0,w1])*Matrix([[d0,d1,d2]])
assert all(expand(M[:,[i,j]].det())==0 for i,j in ((0,1),(0,2),(1,2)))
print('Septic elimination, record combination and coefficient minors verified.')
