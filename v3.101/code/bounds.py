"""Expand the equations of (4), including the minor and the degree counts."""
import limit
from itertools import combinations
from math import prod
from model import (model, auxiliary, at, t, a, b, f, h, h0, i, j, j0, ell, ell0,
                   n, n0, o, Y, A, B, F, G, H, I, J, K, L, N, O)


def degree(p):
    # The value of a projection is an external parameter.
    return max(sum(e[1:-4]) for e in p)


def check_minor(eq):
    x,y,z = ([p.diff(c) for c in (n0,j0,h0)] for p in eq[3:6])
    assert x[0] == 1 and y == [0,-ell0,0] and z == [0,0,at(I,1)]
    assert x[0]*(y[1]*z[2]-y[2]*z[1]) == -ell0*at(I,1)


eq = model()
deg = list(map(degree, eq))
assert deg == [3,3,3,2,2,2,3,3,4,4]+[3]*8
check_minor(eq)
print('18 equation degrees:', *deg)
print('Nonzero terms in each equation:', *map(len,eq))
print('Jacobian minor of rows 4, 5, 6 in N0, J0, H0 is -L(0) I(1).')
gx,gw,qx,qz=auxiliary()[0]
YG=B*F*K*N-I*J*O
XK=A*F*G*O-H*L*N
ng,dg=at(H*YG.diff(t),0),at(B*F*J*O,0)
nq,dq=at(J*XK.diff(t),1),at(A*F*H*N,1)
assert gx==at((A*H).diff(t)*YG,0)+at(A,0)*ng and gw==at(A,0)*dg
assert qx==at((B*J).diff(t)*XK,1)+at(B,1)*nq and qz==at(B,1)*dq
assert degree(ng-Y*dg)==degree(nq-Y*dq)==4
assert degree(gx-Y*gw)==degree(qx-Y*qz)==5
print('Product rules verified. Level equations for g,q have degrees 4,4 after cancellation.')
x8,y8=f-a-h-ell-n+o,f-b-1-i-j+n-o
for name,var,sub,level in [('ordinary',a,x8+a-Y*y8,x8-Y*y8),('infinite',b,y8+b,y8)]:
    assert level.compose(var,sub)==0 and sub.degree(var)==0
    out=[p.compose(var,sub) for p in eq]
    assert max(p.degree(var) for p in out)==0
    assert all(degree(p)<=d for p,d in zip(out,deg))
    check_minor(out)
    print(name,'pencil chart: degrees do not increase. The minor is unchanged.')

# (30), (33), (34), (37) and (39). Three independent quadrics are retained.
rest=deg[:3]+deg[6:]
assert sorted(rest)==[3]*13+[4]*2
curves=[[2]*3+list(q) for q in combinations(rest,12)]
points=[[2]*3+list(q) for q in combinations(rest,13)]
B0=max(map(prod,curves))
B1=max(map(prod,points))
minor=max(sum(d-1 for d in q) for q in curves)
assert (len(curves),len(points))==(455,105)
assert B0==2**3*3**10*4**2==7558272
assert B1==3*B0==22674816 and minor==29
assert 4*B0==30233088 and minor*B0==219189888
print('Degree products for 455 curve paths and 105 point paths:',B0,B1)
print('Finite marks:',4*B0,'Pencil:',B0,'Minor degree:',minor)
print('Conditional total:',minor*B0,'Taylor cutoff:',B1,'Exceptional bases at most:',4*B0)
