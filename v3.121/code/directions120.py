"""No simultaneous triple zero at the origin of the two scale tests.

Run with scale119.py from GST v3.119. Only the exact polynomial Z/x
in the six endpoint variables is imported as a mathematical input.
"""
import limit
from sympy import symbols, Poly, QQ, groebner, prod, expand, factor
from scale119 import Z, x as old_x

u,v,x,y,p,q,T,X,Y = symbols('u v x y p q T X Y')
coords=(u,v,x,y,p,q)
swap=dict(zip(coords,(v,u,y,x,q,p)))
raw=Z.exquo(old_x)
assert tuple(str(j) for j in raw.ring.gens)==tuple(map(str,coords))
assert {sum(m[2:]) for m in raw}==set(range(3,8))
def component(degree):
    return sum(c*prod(j**e for j,e in zip(coords,m))
               for m,c in raw.items() if sum(m[2:])==degree)

f0,f1,f2=map(component,(3,4,5))
polys=(f1,f2,f1.xreplace(swap),f2.xreplace(swap))
# Each pair gives the endpoint coordinates (x,p), up to a nonzero multiple.
def pair(i,t):
    return {'B':(3*t-1,t+1), 'C':(-1,1), 'D':(2*t-1,t)}[i]
def k(i,t):
    a,b=pair(i,t)
    return factor((1+t*t)*a+(1-2*t)*b)
def red(f,unit):
    # Remove factors known to be nonzero at the proposed point.
    while True:
        g=f.gcd(unit)
        if g.total_degree()==0:
            return f.monic().as_expr()
        f=f.exquo(g)
def check(a,b):
    i,j=pair(a,u)
    m,n=pair(b,v)
    ka,kb=k(a,u),k(b,v)
    sub={x:i,p:j,y:T*m,q:T*n}
    # Units for either value of the common endpoint expression.
    unit=u*v*i*j*m*n
    if a=='B':
        unit*=u-1
    if b=='B':
        unit*=v-1
    hh=[Poly(f.xreplace(sub),T,u,v,domain=QQ) for f in polys]
    # On the zero locus of ka and kb the allowed factors are listed below.
    def zero_factor(letter,t):
        return {'B':3*t**2-3*t+2,'C':t+2,'D':t**2-t+1}[letter]
    aa,bb=zero_factor(a,u),zero_factor(b,v)
    assert red(Poly(ka,u,v,domain=QQ),Poly(unit,u,v,domain=QQ))==Poly(aa,u,v,domain=QQ).monic().as_expr()
    assert red(Poly(kb,u,v,domain=QQ),Poly(unit,u,v,domain=QQ))==Poly(bb,u,v,domain=QQ).monic().as_expr()
    zero=[aa,bb]+[h.terms_gcd()[1].as_expr() for h in hh]
    g=groebner(zero,u,v,T,order='lex',domain=QQ)
    assert list(g)==[1]
    # If ka=T*kb is nonzero, substitute T=ka/kb.
    tests=[]
    allowed=Poly(unit*ka*kb,u,v,domain=QQ)
    for h in hh:
        h=h.terms_gcd()[1]
        power=h.degree(T)
        value=sum(c*ka**e*kb**(power-e)*u**i*v**j
                  for (e,i,j),c in h.terms())
        tests.append(red(Poly(value,u,v,domain=QQ),allowed))
    g=groebner(tests,u,v,domain=QQ,order='lex')
    last=Poly(g[-1],u,v,domain=QQ)
    assert red(last,allowed)==1
    print(a+b,'zero: 1, nonzero:',factor(g[-1]),flush=True)

def main():
    A=u+1
    B=(u+1)*X+1-3*u
    C=X+1
    D=u*X+1-2*u
    C1=Y+1
    D1=v*Y+1-2*v
    sub={x:p*X,y:q*Y}
    assert expand(f0.xreplace(sub)-2*p*q*q*A*B*C1*D1)==0
    assert expand(f1.xreplace(sub).subs(u,-1)-4*p*q**3*C1*D1)==0
    assert expand(f1.xreplace(sub).subs({u:1,X:1})-8*p*q**3*C1*D1)==0
    assert expand(B.subs(X,-1)+4*u)==0
    assert expand((u*B-(u+1)*D)+(u-1)**2)==0
    print('Constant coefficient, two first-coefficient specializations and B intersections verified.')
    for a,b in ('BB','CC','CD','DD'):
        check(a,b)
    print('No simultaneous triple zero at the origin over the complex endpoint open set.')
if __name__=='__main__':
    main()
