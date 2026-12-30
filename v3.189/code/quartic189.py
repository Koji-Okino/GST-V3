"""Auxiliary identities for the four-label Wronskian and second-order obstruction."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from sympy import symbols, diff, expand, cancel, prod

a,b,c,w,x = symbols('a b c w x')
C = a+b*x+c*x**2+w*x**3
r,s,t,u = symbols('r s t u')
def divided(y,z):
    return cancel((C.subs(x,y)-C.subs(x,z))/(y-z))
assert expand(divided(r,s)+divided(t,u)-divided(r,t)-divided(s,u)
              -w*(r-u)*(s-t)) == 0
L = symbols('L')
reduced = expand(L*x**4+C-L*prod(x-z for z in [r,s,t,u]))
assert reduced.coeff(x,3)==expand(w+L*(r+s+t+u))
print("Four-label interpolation and logarithmic derivative OK")

dc,dw,h,j,dh,dj = symbols('dc dw h j dh dj')
I=27*w**2*a-9*w*b*c+2*c**3+9*(w*dc-c*dw)
Y=3*w*x+c
dy=3*dw*x+3*w*C+dc
assert cancel(dy-(Y**3+I)/(9*w)-(dw/w+b-c**2/(3*w))*Y) == 0
# Change of frame x -> h*x+j with motion dh*x+dj.
newC=expand((h*C+dh*x+dj).subs(x,(x-j)/h))
A,B,D,W=[newC.coeff(x,k) for k in range(4)]
def dot(p):
    return sum(diff(p,k)*d for (k,d) in [(w,dw),(c,dc),(h,dh),(j,dj)])
assert cancel(3*W*(h*x+j)+D-Y/h)==0
assert cancel(27*W**2*A-9*W*B*D+2*D**3+9*(W*dot(D)-D*dot(W))-I/h**3)==0
print("Transformed coefficients, cubic invariant and first derivatives OK")

J,dJ,m,p,dp,z,w0,w1=symbols('J dJ m p dp z w0 w1')
pair=I.subs({a:0,b:-w-c}).subs({c:J-3*w/2,dc:dJ-3*dw/2})
assert expand(pair-2*J**3+9*J*w**2/2-9*(w*dJ-J*dw))==0
principal=expand(pair.subs({w:2*m*p/z+w0,dw:2*m*dp/z-2*m*p**2/z**2+w1}))
assert principal.coeff(z,-2)==expand(18*m*(1-m)*p**2*J)
v=symbols('v1:6')
Z=[e+(1 if i<2 else -1)*3*m*p/z for i,e in enumerate(v)]
Z.append(-sum(Z))
cube=expand(sum(e**3 for e in Z))
assert cube.coeff(z,-3)==cube.coeff(z,-2)==0
assert 5*c**3+(-5*c)**3==-120*c**3
print("Pair cancellation and double pole coefficient OK")

# Newton identities with odd power sums through five set to zero.
p2,p4,p6=symbols('p2 p4 p6')
powers=[0,0,p2,0,p4,0,p6]
coeff=[1]
for k in range(1,7):
    coeff.append(-sum(coeff[k-j]*powers[j] for j in range(1,k+1))/k)
assert all(coeff[k]==0 for k in (1,3,5))
print("Even polynomial from three vanishing power sums OK")
