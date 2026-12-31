"""Exact checks at z=0 and its reflection. Requires SymPy only."""
import limit
from sympy import Matrix, Poly, QQ, cancel, expand, rem, symbols
u,v,t,w,z,c,e = symbols('u v t w z alpha eta')
def make(u,t):
    return 1+u*u+(1-2*u)*t, (u*u-1)*t*t+2*u*(1-u)*t-1
a,A = make(u,t)
b,B = make(v,w)
M = u*u*t*(2-t*w)+v*v
N = v*v*w*(2-t*w)+u*u
d = 2-t+z*(2-w)
D = u*u-v*v*z
C = u*u+v*v-(u+v)*t*w+t+w
K = a-z*b
h = A+z*z*B+2*z*C
X = u*u*A+z*M
Y = v*v*z*B+N
H = X+Y
T = A*N-z*B*M
P = a*D+d*X
theta = 1+(v*w*z)**2
def reflect(f):
    return f.xreplace({u:v,v:u,t:w,w:t,z:1/z})
for f,g in zip((K,h,H,T,P,theta,D),
               (-K/z,h/z**2,H/z,-T/z,(-P+K*D+d*H)/z**2,
                1+(u*t/z)**2,-D/z)):
    assert cancel(reflect(f)-g)==0
V = u**2*c+M
F = Matrix([K,A-z*c,N-z*e,z*c*e-B*M,b*D+d*V,V+v*v*B+e])
lam = c+2*C+z*B
for lhs,rhs in zip((F[3],F[4],F[5],lam),(T,P-K*D,H,h)):
    assert cancel((z*lhs).subs({c:A/z,e:N/z})-rhs)==0
print('Reflected and lifted systems verified.')
factors = [u**2-2*u+2,u**2-u-1,u**2-u+1]
assert expand((2*u-1)**2*A.subs(t,(1+u**2)/(2*u-1))).cancel()==expand(
    factors[0]*factors[1]*factors[2])
def check(f,expected_m,expected_b):
    # Arithmetic in Q[u]/(f)[w]. U denotes the residue class of u.
    poly = Poly(f,u,domain=QQ)
    assert poly.is_irreducible
    field = QQ.alg_field_from_poly(poly)
    x = field.unit
    y = (1+x*x)/(2*x-1)
    assert x and y and 2-y and 2*x-1
    W = Poly(w,w,domain=field)
    U,S = [Poly.from_list([value],gens=w,domain=field) for value in (x,y)]
    delta = W*(2-S*W)
    n = -U**2
    G = S*delta*(2-S*W)-1
    j0 = -(1+W**2)*delta+(W**2-2*W)*n
    j1 = 2*W*delta
    L0 = ((2-S)*(2*U**2*((U**2-U*S*W+S+W)*delta+n)
                  -(U**2*S*(2-S*W)*delta+n))-U**2*((1+W)*delta+n))
    L1 = ((2-S)*2*U**2*(-S*W)+2*W*U**2)*delta
    R = (j0**2-4*n*W**2*delta).exquo(W**2)
    J = delta*L0**2-n*L1**2
    I = j1*L0-j0*L1
    assert G.degree()==3 and G.gcd(G.diff()*delta).degree()==0
    assert R.degree()==6
    gm = G.gcd(R*J)
    gb = R.gcd(R.diff()*G*delta*I)
    assert gm.degree()==expected_m and gb.degree()==expected_b
    assert R.exquo(gb).gcd(gb).degree()==0
    if f==factors[1]:
        assert gm==W-U
    # Verify the linear reductions delta*B and delta*L independently.
    def reduce_v(expr):
        num = cancel(w*(2-t*w)*expr).as_numer_denom()[0]
        alt = expand(num).coeff(v,2)
        num = cancel(num-alt*(v**2+u**2/(w*(2-t*w))))
        def convert(y):
            vals = Poly(y,u,t,w).terms()
            return sum((U**i*S**j*W**k*int(a) for (i,j,k),a in vals),0*W)
        return convert(num.subs(v,0)),convert(num.expand().coeff(v,1))
    assert reduce_v(B)==(j0,j1)
    assert reduce_v((2-t)*(2*u*u*C-M)-u*u*b)==(L0,L1)
    print(f,'degrees',gm.degree(),gb.degree(),'counts',2*(3-gm.degree()),6-gb.degree())
    return 2*(3-gm.degree())+6-gb.degree()
partial = sum(check(f,i,j) for f,i,j in zip(factors,[1,1,0],[2,3,0]))
assert partial==27
def gold(y):
    return rem(expand(y),u**2-u-1,u)
# One more simple point per golden conjugate.
data = {v:-u,t:u,w:u}
L = (2-t)*(2*u*u*C-M)-u*u*b
assert [gold(f.subs(data)) for f in (a,A,M,N,B,L)]==[0,0,0,0,-4*u-4,-4*u-4]
# A simple point in the lifted six equations, order two for z*lambda.
data = {v:u,t:u,w:u-2,c:-8*u-4,e:14*u+8,z:0}
all7 = Matrix([*F,lam])
assert all(gold(f.subs(data))==0 for f in all7)
J = all7.jacobian((u,v,t,w,c,e,z)).subs(data).applyfunc(gold)
assert gold(J[:6,:6].det())==-128*u-96
assert gold(J.det())==-18432*u-11264
count = 2*(partial+1+2)
assert count==60
print('Per boundary 56 simple contributions and 2 of order two.')
print('Total boundary contribution',2*count)
