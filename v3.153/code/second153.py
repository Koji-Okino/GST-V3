"""Inversion and exact cubic-field verification for profile 211001111003133."""
import limit
from functools import reduce
from itertools import combinations
import sympy as sy

X,Y,Z = plane = sy.symbols('X Y Z')
x,u,v = line = sy.symbols('x u v')
t,r,s = sy.symbols('t r s')
marks = [
    ((0,1,-1), [('35',3,1)]),
    ((1,0,0), [('1',2,0), ('34',1,1)]),
    ((1,1,1), [('45',3,0)]),
    ((0,1,0), [('3',1,0), ('14',1,1)]),
    ((0,0,1), [('2',1,0)]),
    ((1,0,-1), [('15',1,1)]),
    ((1,0,1), [('12',1,0)]),
    ((1,1,0), [('13',1,0)]),
]


def zero(expr):
    assert sy.cancel(expr)==0, expr


def check_marks():
    weights={'25':3}
    for point,blocks in marks:
        for label,w,h in blocks:
            i,j,k,l,m=[int(c in label) for c in '12345']
            p=(i-l,k-l,j-m)
            z=next(a for a in p if a)
            assert p==tuple(z*c for c in point) and m-l==z*h
            assert label not in weights
            weights[label]=w
    labels=list('12345')+[''.join(pair) for pair in combinations('12345',2)]
    assert ''.join(str(weights.get(b,0)) for b in labels)=='211001111003133'


def order(f,q):
    shifted=f.subs({x:x+i for x,i in zip(plane,q)})
    return min(sum(m) for m in sy.Poly(shifted,*plane).monoms())


A0=X-Z
B0=3*X*Y-X*Z-Y*Z-Z**2
C0=2*X-Y-Z
U=-3*(X-Y)*A0*(Y+Z)**2*B0
V=2*Y*Z*C0**2*B0
W=-6*Y*Z*A0*(Y+Z)*C0**2
P=3*x*(u+v)**2+2*u*v**2
Q=x*(u+v)*(3*u-v)-2*u*v**2
R=P+6*u**2*v+2*u*v**2
S=x*(u+v)+u*v
phi=(-(3*u+v)*S*P,u*v*(3*u+v)*Q,-3*(u+v)*S*Q)


def check_inverse():
    orders=[tuple(order(f,q) for f in (U,V,W)) for q,_ in marks]
    assert orders==[(3,3,3)]*3+[(2,2,2),(1,1,1),(1,2,1),(1,1,2),(1,1,1)]
    assert sum(min(z)**2 for z in orders)==35
    assert sy.gcd((Y+Z)*A0,B0)==1
    assert all(sy.Poly(f,*plane).is_homogeneous and sy.total_degree(f)==6 for f in (U,V,W))
    assert all(sy.Poly(f,*line).is_homogeneous and sy.total_degree(f)==6 for f in phi)
    inv=dict(zip(line,(U,V,W)))
    a,b,k,p,q=(sy.factor(f.xreplace(inv)) for f in (u+v,3*u+v,S,P,Q))
    composed=(-b*k*p,V*W*b*q,-3*a*k*q)
    c=sy.factor(composed[0]/X)
    assert c!=0 and all(sy.total_degree(f)<=2 for f,e in sy.factor_list(c)[1])
    for f,y in zip(composed,plane):
        assert sy.factor(f/(c*y))==1
    for (point,blocks),f in zip(marks,(P,Q,R,S,3*u+v,u,v,u+v),strict=True):
        assert sy.total_degree(f)==sum(w for _,w,_ in blocks)
        for h in sy.Matrix(phi).cross(sy.Matrix(point)):
            assert sy.reduced(h,[f],*line,domain=sy.QQ)[1]==0
    print('Profile 211001111003133. Eight marks, degree-six maps and degree-35 divisor verified.')


M=17*r**3-3*r**2+3*r-1
s0=(187*r**2+18*r+37)/10


def mod(f):
    num,den=sy.fraction(sy.cancel(f.subs(s,s0)))
    return sy.Poly(num*sy.invert(den,M,r),r,domain=sy.QQ[t]).rem(
        sy.Poly(M,r,domain=sy.QQ[t])).as_expr()


def check_height():
    xr=2*r/((r+1)*(3*r-1))
    xs=-s/(s+1)
    xt=sy.cancel((xr*(t-s)-xs*(t-r))/(r-s))
    sub={x:xt,u:t,v:1}
    p,q,h,b=[f.xreplace(sub) for f in (P,Q,R,S)]
    zero(q.subs(t,r))
    zero(b.subs(t,s))
    zero(h-2*t*(3*t+1)-p)
    zero(3*(t+1)*b-t*(3*t+1)-p)
    aa=sy.cancel(q/(t-r))
    bb=sy.cancel(b/(t-s))
    X1,Y1,Z1=[f.xreplace(sub) for f in phi]
    H=aa*bb*h*(3*t+1)*(t+1)
    j0=xt.subs(t,0)/(r*s)
    jr=-sy.diff(q,t).subs(t,r)*(r+1)*(3*r+1)/(2*(r-s))
    js=sy.diff(b,t).subs(t,s)*(s+1)*(3*s+1)/(s-r)
    for z,y,val in [(0,X1,j0),(r,X1,jr),(s,Y1,js)]:
        zero((H/y).subs(t,z)-val)
    L=sy.interpolate([(0,1),(r,-(3*r+1)*(3*r-1)/2),(s,2*(3*s+1))],t)
    J=sy.cancel((p*L+2*t*(3*t+1)**2)/(3*(t-r)*(t-s)))
    assert sy.Poly(J,t).degree()==3
    zero(J.subs(t,0)-j0)
    F=(9*r**2-1)*s**2+(12*r**2+2*r)*s+2*r**2
    G=((27*r**4+72*r**3+42*r**2-16*r-1)*s**2
       +(12*r**3+32*r**2-4*r)*s+12*r**4+8*r**3+8*r**2)
    zero(J.subs(t,r)-jr+2*(3*r+1)*F/(3*s*(r-s)**2*(3*r-1)))
    zero(J.subs(t,s)-js+(3*s+1)*G/(6*r*(r+1)*(r-s)**2*(3*r-1)))
    zero(sy.resultant(F,G,s)-108*r**4*(r+1)**2*(3*r+1)**3*M)
    assert sy.Poly(M,r).is_irreducible and sy.discriminant(M,r)==-6912
    assert M.subs(r,sy.Rational(28,100))<0<M.subs(r,sy.Rational(29,100))
    lin=sy.expand(F*G.coeff(s,2)-G*F.coeff(s,2))
    assert sy.degree(lin,s)==1
    assert mod(lin.coeff(s))!=0 and mod(F)==mod(G)==0
    assert mod(s*r*(s-r)*(r+1)*(s+1)*(3*r+1)*(3*s+1)*(3*r-1))!=0
    print('Height identities and eliminant verified. A unique real pair is defined over a cubic field.')
    return tuple(mod(i) for i in (aa,bb,p,q,h,b,J,X1,Y1,Z1))


def check_example(data):
    aa,bb,p,q,h,b,j,x1,y1,z1=data
    K=sy.QQ.algebraic_field(sy.CRootOf(M,0))
    def poly(f):
        return sy.Poly(sy.sympify(f).subs(r,K.ext),t,domain=K)
    def common(fs):
        return reduce(lambda a,b:a.gcd(b),fs)
    a1,b1,p1,q1,h1,k1,J,X1,Y1,Z1=map(poly,data)
    H=a1*b1*h1*poly((3*t+1)*(t+1))
    fs=[J*X1,H+J*Z1,J*Y1,poly(0),H]
    assert common(fs).is_one and max(f.degree() for f in fs)==9
    ts=[(f-g)*(g-h)*(h-f) for f,g,h in combinations(fs,3)]
    assert all(not a.is_zero for a in ts) and 27-max(f.degree() for f in ts)==1
    D=common(ts)
    assert D.degree()==17 and D.is_sqf
    assert D==(p1*q1*h1*k1*J*poly((3*t+1)*t*(t+1))).monic()
    # Homogeneous reduction via leading coefficient at infinity.
    factors={'1':a1,'2':poly(3*t+1),'3':b1,'12':None,'13':poly(t+1),
             '14':poly(t-s0),'15':poly(t),'25':J,'34':poly(t-r),'35':p1,'45':h1}
    for label,f in factors.items():
        for i,k in combinations(range(5),2):
            same=(str(i+1) in label)==(str(k+1) in label)
            d=fs[i]-fs[k]
            if f is None:
                assert (d.degree()<9)==same
            else:
                assert (d.rem(f).is_zero if same else d.gcd(f).is_one)
    ds=[mod(sy.discriminant(e,t)) for e in (aa,p,h,j)]
    assert ds==[(26911*r**2+3360*r+5443)/72,-(51731*r**2+5304*r+10587)/2,
                (36873*r**2+3812*r+7627)/2,(6790157*r**2-9445694*r+1832949)/5184]
    assert 6790157*29**2-9445694*28*100+1832949*100**2<0
    print('Cubic-field tuple verified. Gcd one, squarefree degree 17+1, all split labels, 14 real roots.')


if __name__=='__main__':
    check_marks()
    check_inverse()
    check_example(check_height())
