"""Two exact eliminations for supports AFHJLNO and BFHIJNO.

Run with Python -B. Coefficient extraction uses only reduced identities.
Capital letters here denote constant terms of reduced factors.
"""
import limit
import csv
from collections import Counter
from pathlib import Path
from sympy import symbols, cancel, expand, Poly, rem, resultant, gcd, QQ

t, r, y, L = symbols('t r y L')
K = t - 1

def coeff(f, degree):
    return expand(f).coeff(t, degree)

def monic_gcd(f, g):
    return Poly(gcd(f, g), r, domain=QQ).monic().as_expr()

def input_check(root):
    def data(name):
        with (Path(root)/name).open(encoding='ascii',newline='') as fd:
            return list(csv.DictReader(fd,delimiter='\t'))
    rows=data('common116.tsv')
    rays=data('rays.tsv')
    assert len(rows)==154 and len(rays)==431
    targets=['AFHJLNO','BFHIJNO']
    orient = [{v['cone_id']:v for v in rows
               if set(v['M'])&set('ABFHIJLNO')==set(w)}
              for w in targets]
    assert all(len(s)==28 for s in orient)
    for v in orient[0].values():
        assert orient[1][v['mirror_id']]['mirror_id']==v['cone_id']
        M=v['M']
        assert all(y+'2' not in M for y in 'FHN')
        assert ('J' if v['ray_ids']=='2,8,9' else 'O')+'2' not in M
    counts=Counter(v['ray_ids'] for v in orient[0].values())
    assert counts=={'2,8':12,'2,8,268':4,'2,8,9':12}
    for j,ones,twos in [(2,'MF MH MJ MN MO',''),(8,'MA ML MP MV',''),
                        (9,'MA MF MH MN','MJ MP MW'),
                        (268,'GF GI GJ GN GZ GW','GB GO')]:
        expected=dict.fromkeys(ones.split(),1)|dict.fromkeys(twos.split(),2)
        assert {k:int(t) for k,t in rays[j-1].items() if int(t)}==expected
    print('Seven-factor supports AFHJLNO and BFHIJNO: 28 reflected pairs.')
    print('Rays and multiplicities verified for groups of sizes 12, 4 and 12.')

def equal():
    # The l = -1 branch. The l = 0 branch is elementary.
    D = 2*r*(r-1)
    v, c, P = 1+D, -D, -2-D
    H, I = 2*L*(r-1), y*L/r
    F = D*I/2
    J, N, b = -F/L, -r*I, -y**2/(4*r)
    O = b*r*L
    i = (F-J+L*v-1)/c
    E = (t+H)*K*(t+N)-t*(v*t+J)*(t+O)-D*(t**2+i*t+I)*(-t+L)
    U = (v*t+J)*(-t+L)-K*(t+F)-t*(t+O)*P
    Y = y**2-4*y-2
    assert cancel((2*N-2*O-L)*2/L - Y) == 0
    def reduce_y(expr):
        g = cancel(expr)
        assert g.as_numer_denom()[1].is_number
        return expand(rem(g, Y, y))
    A = reduce_y(2*coeff(E,2)/L)
    B = reduce_y(-2*coeff(E,1)/L)
    C = reduce_y(-coeff(U,1))
    assert A == 4*r**2*y-6*r**2-6*r*y+10*r+2*y-5
    assert B == -4*L*r**2+2*L*r*y+4*L*r-2*L*y-2*L+3*r*y+8*r-5*y-6
    assert C == 2*L*r**2*y-L*r**2-L*r*y+L*r+L*y-r*y+y-1
    W = resultant(B,C,L)
    assert monic_gcd(resultant(A,Y,y), resultant(W,Y,y)) == 1
    print('Equal orders, l = -1: monic gcd 1.')

def unequal():
    # r, L, c and l+2 are all nonzero.
    l = 2*r*(r-1)
    o, c = l+1, l-1
    H, F, I = -L/r, y*L, 2*y*L/c
    J, i, q = y, 2*y, H/r
    b = -r*y**2*(l+2)/c
    N, O = -r*I, -b*r*L
    assert cancel(I*F*(l+2)-2*b*L*H) == 0
    E = (t+H)*K*(t+N)-t*(t+J)*(t*o+O)+(t**2+i*t+I)*(l*t+L)
    U = (t+H)*(t**2+i*t+I)+t*(t-b)*(t+F)-K*(t+N)*(2*t+q)
    S = (t+J)*(l*t+L)-K*(t+F)-c*(t**2+i*t+I)
    def linear(expr):
        g = cancel(expr)
        assert g.as_numer_denom()[1].is_number and Poly(g,L).degree()==1
        return expand(g)
    f1 = linear(r*c*coeff(E,2))
    f2 = linear(r*c*coeff(E,1)/L)
    f3 = linear(r**2*c*coeff(U,2))
    f4 = linear(coeff(S,1))
    assert f2 == 2*L*r*y-2*r**5*y**3+2*r**4*y**3-2*r**3*y**3+8*r**3*y-6*r**2*y+2*r**2-2*r*y-2*r-1
    assert f4 == -L*y+L-2*r**2*y+2*r*y+2*y+1
    G1,G3,G4 = [resultant(f,f2,L) for f in (f1,f3,f4)]
    d = monic_gcd(resultant(G1,G4,y),resultant(G3,G4,y))
    assert d == expand(r**12*(r**2-r+1)**2*c**2/4)
    print('Unequal orders: monic gcd r^12 (r^2-r+1)^2 (2r^2-2r-1)^2 / 4.')

if __name__ == '__main__':
    input_check(Path(__file__).resolve().parents[1]/'results')
    equal()
    unequal()
