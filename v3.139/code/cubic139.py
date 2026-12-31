"""Check the fixed A,F,J cubic and the two-column reconstruction at M=1."""
import limit
from flint import fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(tuple('XTabdRerufhijlosvw'))
X,T,a,b,d,R,e,r,u,f,h,i,j,l,o,s,v,w = ring.gens()
# s,v,w denote the sums for F,J,L. Here r=rho and u=mu.
A,B,M = X-a,X-b,X-1
F,J,L = X**2-s*X+f,X**2-v*X+j,X**2-w*X+l
assert 2*b*d*(r*T*f-a*j*j) == (r*h*(2*T*i-j*l)+j*(r*h*l-2*a*b*d*j)
                                -2*r*T*(h*i-b*d*f))
assert (J*L-X*A*F).degrees()[0] == 3 and (J*L-X*A*F).subs({'X':0}) == j*l

# Treat R and e as symbols. Keep J(1)(1+e-D)-(a-1)F(1) explicit.
C = 2*(s-v)
D = 2-a-s+2*C-v
sIT = C*T+R
sLT = 2*T*T+D*T+2*R
lT = 2*T*T+e*T+2*R
LT = T*X*X-sLT*X+lT
I2 = 2*T*T*X*X-2*T*sIT*X+j*lT
assert 2*T*T == (a+s+v-2)*T-2*sIT+sLT
err = (1-v+j)*(1+e-D)-(a-1)*(1-s+f)
P = (2*(v-C)*T**3 + (e-j+v*D+f+a*s-2*C-2*R)*T**2
     + (2*v*R-j*e)*T - 2*j*R)
assert T*J*LT + T*T*X*A*F - I2*M*(X-T) == X*M*P + X*T*T*err
assert P.degrees()[1] == 3 and P.subs({'T':0}) == -2*j*R
print('Verified rho*T*f = a*j^2, the cleared quartic identity and the cubic.')

# Work modulo I=X^2-rX+i, now using r for its root sum.
I = X*X-r*X+i
U,W = (d*F)%I,(L*M)%I
V = U+W
Y = X*V%I
assert (d*B*F+L*M*(X-u))%I == Y-b*U-u*W
def det(p,q):
    x,y = p.subs({'X':0}),q.subs({'X':0})
    return x*q.subs({'X':1})-y*p.subs({'X':1})
p = V.subs({'X':0})
q = V.subs({'X':1})-p
assert det(V,b*U+u*W)==(u-b)*det(U,W)
assert 4*det(V,Y)==(2*p+r*q)**2+(4*i-r*r)*q*q
print('Verified the remainder system and its determinant identity.')
