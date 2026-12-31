"""Polynomial identities and an exact integer comparison for the last 112 orders."""
from fractions import Fraction as Rat
from pathlib import Path
import sympy as s
import sys
if not __debug__:raise RuntimeError('Enable assertions')
def zero(a):assert s.cancel(a)==0,a
t,X,Y,T=s.symbols('t X Y T')
ps,rq=t*Y-X,t*X-Y
zero(ps+t*rq-(t*t-1)*X)
zero(rq+t*ps-(t*t-1)*Y)
N=t*t*(T+X*X+Y*Y)-2*t*X*Y
zero(N-ps**2-t*t*T-(t*t-1)*X**2)
zero(N-rq**2-t*t*T-(t*t-1)*Y**2)
zero(t*t*(ps**2+rq**2)+t**4*T-t*t*N-t*t*(X*X+Y*Y)+2*t**3*X*Y)
print('Equations (17)-(18): both expressions for N and the quartic subtraction verified.')
h,U,k,V,p,q=s.symbols('h U k V p q',real=True)
W=h*h+U*U
g=(U*U-h*h)/W
j=2*h*U/W
r=2*U-p*g
w=h-s.I*U
e=p*(j+s.I*g)
f=s.expand(s.I*(t-w)**2*(t-e))
P=-r*t**2+2*h*(p+U)*t-p*W
Q=t**2-(2*h+p*j)*t+2*U*p-g*W
zero(f-P-s.I*t*Q)
zero(e*s.conjugate(e)-p*p)
zero(2*U*p-g*W-(p*r+g*(p*p-W)))
zero(2*h*(p+U)-r*p*j+j*g*(W-p*p)-2*h*(U*(1+g)-p*g))
zero(s.discriminant(P,t)-2*W*((1+g)*(p-U)**2-2*g*U*U))
zero(2+2*g-(1+g)**2-(1-g**2))
ell=s.symbols('ell')
# q H = pq + ps - r ell
left=q*Q.subs(t,0)+2*h*(p+U)-r*(p*q+p*j-r*ell)+ell
right=ell*(1+r**2)+2*h*(U*(1+g)-p*g)-(q+j)*g*(W-p*p)
zero(left-right)
print('Cubic, discriminant and the coefficient comparison for m < 0 verified.')
for mu in (-1,1):
    Z=k*k+V*V
    H=2*k*V/Z
    delta=(V*V-k*k)/Z
    u=mu*(k-s.I*V)
    v=mu*q*(H+s.I*delta)
    R=-mu*(2*V-q*delta)*t*t+2*k*(q+V)*t-mu*q*Z
    S=t*t-mu*(2*k+q*H)*t+2*V*q-delta*Z
    zero(s.I*(t-u)**2*(t-v)-R-s.I*t*S)
    alpha=t*t-2*p*j*t+p*p
    beta=t*t-2*mu*q*H*t+q*q
    zero(s.expand(alpha*beta).coeff(t,2)-(p*p+q*q+4*mu*p*q*j*H))
print("Both choices of sign for the second cubic verified.")
def H(a):return 2*a/(1+a*a)
def delta(a):return (1-a*a)/(1+a*a)
rows=[]
for i in range(21,45):
    for j in range(30):
        y,Y,a,A=[Rat(v,30) for v in (i,i+1,j,j+1)]
        T=delta(a)+Y*H(A)-(y+Y**(-3))/(4*H(A))
        upper=A*T*(1+T/2)/y**3 if T>0 else Rat(0)
        assert 100*upper.numerator<91*upper.denominator
        rows.append((upper,i,j,T))
assert max(rows)[:3]==(Rat(10913385035385981580721,12035785115970572140800),27,21)
assert len(rows)==720
raw=''.join(f'{i} {j} {T} {u}\n'for u,i,j,T in rows).encode('ascii')
path=Path(__file__).resolve().parents[1]/'results/rectangles.txt'
if sys.argv[1:]==['--generate']:path.write_bytes(raw)
assert raw==path.read_bytes()
print('720 exact rectangles, positive upper endpoints:',sum(t>0 for u,i,j,t in rows))
print('Maximum < 91/100, with (i,j) = (27,21):',max(rows)[0])

