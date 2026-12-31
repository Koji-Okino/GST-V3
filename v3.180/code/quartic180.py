"""Exact eliminations for profile 111222422422332."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name('limit.py')))
import sympy as s
x,h,t,y,m,r=s.symbols('x h t y m r')
a=x+1
b=x-1
W=t*t+h

def D(a,b):
    # The derivative at b determines the monic quadratic, up to scale.
    V=b*b+h+2*b*(b-a)
    Wb=b*b+h
    K=(3*b-a)*(b-a)*Wb
    M=V*(t-b)*(3*(t+b)-2*a)+3*K
    alpha=27*(3*b-a)**3*(b-a)*Wb
    F=s.expand(M**3-alpha*(t-a)**2*W**2)
    d,rem=s.div(F,(t-b)**2,t)
    assert rem==0 and s.degree(d,t)==4
    return d

def odd(d,e):
    p=s.Poly(d*e,t)
    assert p.nth(7)==0
    return [p.nth(k) for k in (5,3,1)]

def fourth(d,e,z):
    p=s.Poly(d*e,t)
    F=sum(p.nth(2*i)*y**i for i in range(5))
    A,B,C,D=[s.diff(F,y,i).subs(y,-z) for i in range(4)]
    return s.expand(A),s.expand(4*A*C-3*B**2),s.expand(8*A**2*D-3*B**3)

def monic(expr,var):
    return s.Poly(expr,var,domain='QQ').monic().as_expr()
def same(p,q,var):
    assert s.expand(monic(p,var)-monic(q,var))==0

d=D(a,b)
e=D(b,a)
oddvals=odd(d,e)
f,g,k=[s.cancel(p/x).subs(x**2,y) for p in oddvals]
assert all(s.expand(x*q.subs(y,x*x)-p)==0 and x not in q.free_symbols
           for p,q in zip(oddvals,[f,g,k]))
same(s.gcd(s.resultant(f,g,h),s.resultant(f,k,h)),(y-4)**9*(y-1)**19,y)
print('D=4, generic case: (y-4)^9 (y-1)^19.')
A,B,C=fourth(d.subs(x,0),e.subs(x,0),h)
same(s.gcd(B,C),(9*h**3-29*h**2+91*h+1)**3,h)
assert s.rem(A,s.gcd(B,C),h)==0
print('D=4, x=0: the gcd of the fourth-power tests divides the nonzero value.')
special={x:2,h:3}
M=t**2-2*t+r
d2,rem=s.div(s.expand(64*M**3-(r-1)**3*(t-3)**2*(t*t+3)**2),(t-1)**2,t)
assert rem==0
e2=e.subs(special)
_,B,C=fourth(d2,e2,3)
same(s.gcd_list(odd(d2,e2)+[B,C]),1,r)
print('D=4, x=2: gcd one.')

T=(t-b)*W
L=(t-a)**2*(t+2*a-b)
N=T+m*L
e=s.expand((2*T+m*L)*(t+2*a-b))
assert s.expand(N**2-T**2-m*(t-a)**2*e)==0
disc=s.cancel(s.discriminant(N,t)/(m+1))
f,g,k=odd(d,e)
G=[s.resultant(u,v,m) for u,v in ((f,g),(f,k),(g,k),(f,disc),(g,disc))]
same(s.gcd_list([s.resultant(G[0],p,h) for p in G[1:]]),
     x**3*(x-2)**36*(x-1)**13*(x+1)**58,x)
print('D=2, generic case: x^3 (x-2)^36 (x-1)^13 (x+1)^58.')
same(s.gcd_list([p.subs(x,0) for p in G]),(h+5)*(7*h-1)**2,h)
sub={x:0,h:s.Rational(1,7)}
d0,e0=[p.subs(sub) for p in (d,e)]
_,B,C=fourth(d0,e0,sub[h])
same(s.gcd_list(odd(d0,e0)+[B,C]),1,m)
print('D=2, x=0: (h+5)(7h-1)^2, then gcd one at h=1/7.')
basis=s.groebner(odd(d2,e.subs(special))+[disc.subs(special)],r,m,domain='QQ',order='lex')
assert list(basis)==[1]
print('D=2, x=2: unit ideal over QQ.')

# Short certificate at the last exceptional fiber, without using J.
f2, g2, j2 = odd(d2,e.subs(special))
res1, res2 = [s.resultant(f2, u, m) for u in (g2,j2)]
assert s.degree(res1,r)==s.degree(res2,r)==6
same(s.gcd(res1,res2),1,r)
print('D=2, x=2: coprime sextics in r from the odd coefficients alone.')
# The two parameter intervals after (47), and the branch s=1.
S,D,C=s.symbols("S D C")
relation=(2*D-C)*(S-1)-2*(D**2-S)
assert s.expand((S-1)*C+relation-2*(S-D)*(D+1))==0
assert s.expand((S-1)*(4*D-C)-relation-2*(D-1)*(S+D))==0
assert s.expand(relation.subs(S,1)+2*(D-1)*(D+1))==0
print('Parameter identities after (47), including s=1, verified.')
