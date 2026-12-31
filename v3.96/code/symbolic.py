"""Exact identities for the reconstruction. Read Sections 1-4 for the proof."""
import limit
from sympy import symbols, expand, rem, linear_eq_to_matrix, Matrix, Rational

def zero(*polys):
    for p in polys:
        assert expand(p)==0, p

A,B,F,G,H,I,J,K,L,N,O,W,Z = symbols('A B F G H I J K L N O W Z')
a,b,t,i,i0,l,l0,omega,zeta,Y = symbols('a b t i i0 l l0 omega zeta Y')
z,w = A*B*F*H*K*N, A*B*F*G*J*O
x,y = w-B*H*J*L*N,z-A*H*I*J*O
D = x-y
U = H*K*N-G*J*O
zero(z-w-A*B*F*U,D-H*J*(A*I*O-B*L*N)+(z-w))
zero((D-w).subs({A:0,B:a-b})-(b-a)*H*J*L*N,
     (D+z).subs({B:0,A:b-a})-(b-a)*H*I*J*O)
expr = (t*t+i*t+i0)*(t*t+l*t+l0)*(omega-t)*(t-1+zeta)+(t-a)**2*(t-b)**2*t*(t-1)
gap = omega-zeta-2*a-2*b-i-l
zero(expand(expr).coeff(t,6),expand(expr).coeff(t,5)-gap)
zero((1+Y*(b-1))**2-1-Y*(omega-2*a-2-i-l)+Y*gap.subs(zeta,Y*(b-1)**2))
print('Products, endpoint signs before division, leading cancellations and completion of the square agree.')

n,o = symbols('n o')
def fi(N,O):
    return L*O*W+2*A*B*K*N
def fl(N,O):
    return I*N*Z-2*A*B*G*O
zero(F*H*fi(N,O)-(F*H*L*O*W+2*z), F*J*fl(N,O)-(F*I*J*N*Z-2*w),
     fi(N,O)*o-fi(n,o)*O-2*A*B*K*(N*o-n*O),
     fl(N,O)*n-fl(n,o)*N-2*A*B*G*(N*o-n*O))
# In the formal identities replace lambda*I*L by U.
zero(K*(A*F*G*O-H*L*N)-G*O*(A*F*K-J*L)+U*L,
     G*(B*F*K*N-I*J*O)-K*N*(B*F*G-H*I)-U*I,
     (y-w+A*J*O*(H*I+B*F*G)).subs(N,0),
     (x-z+B*H*N*(J*L+A*F*K)).subs(O,0))
f=A*I*O+B*L*N
atG={G:0,K:-1,F:J*L/A}
atK={G:1,K:0,F:-H*I/B}
zero((x-z).subs(atG),y.subs(atG)+H*J*f,
     (y-w).subs(atK),x.subs(atK)+H*J*f)
print('Remainder equations, both kernel eliminations and the identities for all six final tests agree.')

A,B,G,K,I,L,W,Z = t+1,t-2,t,t-1,t*t-3*t+3,t*t+t+1,3-t,t+2
u = symbols('n1 n0 o1 o0')
N,O = t*t+u[0]*t+u[1],t*t+u[2]*t+u[3]
eqs = [r.coeff(t,k) for r in (rem(fi(N,O),I,t),rem(fl(N,O),L,t)) for k in (0,1)]
M,v = linear_eq_to_matrix(eqs,u)
assert M==Matrix([[6,-2,-6,6],[-8,-2,12,2],[2,8,-2,-4],[10,-2,-6,2]])
assert M.det()==2880 and v==Matrix([12,-12,4,4])
sol = M.inv()*v
assert sol==Matrix([-Rational(5,9),1,-Rational(13,9),Rational(13,9)])
residue = rem((A*I*O+B*L*N).subs(dict(zip(u,sol))),G*K,t)
zero(3*residue-7+14*t)
print('Worked tuple verified from polynomial division. Determinant 2880 and remainder (7-14t)/3.')
