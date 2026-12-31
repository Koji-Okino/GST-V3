"""Check the rational identities used at gap six, in characteristic zero."""
import limit
from itertools import combinations
import sympy as s
def zero(x):
    assert s.cancel(x)==0,x
p,l,u,c,b,a0,up,cp,f,a,h,X,Y,T=s.symbols('p l u c b a0 up cp f a h X Y T')
I=27*u**2*a0-9*u*b*c+2*c**3+9*(u*cp-c*up)
Z=3*u*f+c
v=up/u+b-c**2/(3*u)
zero(3*up*f+3*u*(a0+b*f+c*f**2+u*f**3)+cp-(Z**3+I)/(9*u)-v*Z)
for j in range(1,5):
    assert 2*j+1<=3*j
# At a balanced pair both residues come from the same integer.
types=[]
for k in range(1,8):
    for m0 in range(1,8):
        m=min(k,m0)
        extra=k+3*m0-4*m
        if m+extra<=(2 if k==m0 else 3):
            types.append((k,m0,extra))
assert sorted(types)==[(1,1,0),(2,1,1),(2,2,0),(3,1,2),(3,2,1)]
def local(values):
    z=[3*p*t-p-l for t in values]
    return tuple(s.factor(expr) for expr in
                 (sum(t**3 for t in z)-sum(z)**3,
                  p*sum((t-r)**2 for t,r in combinations(values,2)),
                  sum(t*t for t in z)/p))
Is=I.subs({u:p,c:-l-p,b:l,a0:0,up:-p,cp:l+p})
zero(Is+(p-2*l)*(2*p-l)*(p+l))
single=local([1,0,0,0,0])
pair=local([1,1,0,0,0])
three=local([1,l/p,0,0,0])
two=local([1,1,l/p,0,0])
for row,S in zip((single,pair,three,two),
                 (12*(l+p)*(10*l*l+2*l*p+p*p),
                  6*(p-2*l)**2*(5*l+2*p),
                  3*(l+p)*(4*l*l-l*p+4*p*p),-6*Is)):
    zero(row[0]-S)
zero(single[0].subs(l,0)-12*p**3)
zero(Is.subs(l,0)+2*p**3)
assert [expr.subs({p:3,l:1}) for expr in (pair[0],Is)]==[66,-20]
for k,m,val in [(2,1,s.Rational(33,10)),(3,1,s.Rational(156,35)),(3,2,s.Rational(15,7))]:
    zero((pair[0]+val*Is).subs({p:k+m,l:m}))
q=(12-2*a)*p**2+(24+5*a)*p+120-2*a
zero((single[0]+a*Is).subs(l,1)-(p+1)*q)
zero((three[0]+a*Is).subs(l,1)-p*(p+1)*(5*a-3-(2*a-12)*(p+1/p)))
assert s.solve(q.subs(a,6),p)==[-2] and s.solve(q.subs(a,60),p)==[0,3]
print('Cubic equation, local orders, all four leading terms and exceptional ratios OK.')
zero(single[1]-4*p)
zero(single[2].subs(l,1)-(8*p+4+5/p))
zero(three[1].subs(l,1)-(4*(p+1/p)-2))
zero(three[2].subs(l,1)-(8*(p+1/p)-2))
for k,m,r1,r2 in [(1,1,12,s.Rational(45,2)),(3,1,24,s.Rational(173,4)),(3,2,30,55)]:
    assert [v.subs({l:m,p:k+m}) for v in pair[1:]]==[r1,r2]
s0=5*c**3+(-5*c)**3
slope=s.solve(s0+a*I.subs(u,0),up)[0]
zero(5*c**2/slope-45*a/(2*a-120))
E=2*X+Y+3*T
A=h+4-E/2
B=6*h-6+E/2
N=B-X-2*Y
U=h-4+T-Y
zero(A+N+X+Y+T-6*h-2-U)
sigma=-(24+5*a)/(12-2*a)
pi=(120-2*a)/(12-2*a)
R=(5*a-3)/(2*a-12)
M=-(12*N+24*X+30*Y+T*(4*R-2))/4
res=8*M+4*A+5*(A*sigma-M)/pi+(45*N/2+173*X/4+55*Y+T*(8*R-2)+45*a*U/(2*a-120))
poly=(35*a+1140)*X+(660-74*a)*Y+(480*a-720)*h+(120*a+630)*T-420*a-2880
zero(4*(a-60)*res-poly)
zero(res.subs(a,s.Rational(156,35))+(840*X+214*Y+920*h+755*T-3080)/144)
ay=s.Rational(15,7)
zero(M.subs(a,ay)+3*(2*X+Y+6*h+T-6))
assert sigma.subs(a,ay)==-s.Rational(9,2) and pi.subs(a,ay)==15
zero(M.subs({X:0,Y:0})+18*(h-1)+T*(13*a-51)/(2*(a-6)))
alpha=s.solve(poly.subs({X:0,Y:0}),a)[0]
zero(alpha-(24*h+96-21*T)/(16*h+4*T-14))
top=s.Rational(96,25)
assert alpha.subs({h:4,T:0})==top
disc=s.discriminant(q,p)
assert disc.subs(a,top)<0 and sigma.subs(a,top)==-10
assert all(v>0 for v in s.Poly(s.diff(disc,a),a).all_coeffs())
assert s.factor(s.diff(sigma,a))==-27/(a-6)**2
print('Residues, zero count, elimination, two substitutions and final discriminant OK.')

# Additional checks for (21). Only the first two Laurent coefficients of u,b
# can affect orders -3 and -2 of I. Here r is the inverse local parameter.
r,m,u0,b0=s.symbols('r m u0 b0')
U0=2*m*r+u0
B0=m*r+b0
C0=-U0-B0
jet=s.expand(I.subs({u:U0,b:B0,c:C0,a0:0,up:-2*m*r**2,cp:3*m*r**2}))
zero(jet.coeff(r,3))
zero(jet.coeff(r,2)-9*m*(1-m)*(u0-2*b0))
zero(jet.coeff(r,2).subs(m,1))
# At a balanced pair, the six constant terms sum to zero.
z0=list(s.symbols("z0:5"))
z0.append(-sum(z0))
balanced=s.expand(sum((3*m*sg*r+z)**3 for sg,z in zip((1,1,-1,-1,-1,1),z0)))
zero(balanced.coeff(r,3))
zero(balanced.coeff(r,2))
for k,l0 in ((1,2),(2,1)):
    sub={p:k+l0,l:l0}
    assert Is.subs(sub)!=0
    zero((two[0]+6*Is).subs(sub))
for k,l0 in ((2,1),(3,1),(3,2)):
    assert Is.subs({p:k+l0,l:l0})!=0
j=s.symbols("j", integer=True, positive=True)
zero(3*j-(2*j+1)-(j-1))
print('Fiber checks: balanced jets, equal and unequal 221, exceptional pair denominators OK.')
