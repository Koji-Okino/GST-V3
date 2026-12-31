"""Exact sextic inversion and height interpolation for profile 210001211333010."""
import limit
from itertools import combinations
import sympy as sy

X,Y,Z = plane = sy.symbols('X Y Z')
x,u,v = line = sy.symbols('x u v')
t,r,a = sy.symbols('t r a')
marks = [
    ((0,1,1), [('23',3,0)]),
    ((1,0,0), [('1',2,0), ('35',1,1)]),
    ((1,1,-1), [('25',3,1)]),
    ((1,1,0), [('13',2,0)]),
    ((0,0,1), [('2',1,0)]),
    ((0,1,0), [('15',1,1)]),
    ((1,0,-1), [('14',1,1)]),
    ((1,0,1), [('12',1,0)]),
]


def zero(expr):
    assert sy.cancel(expr)==0, expr


def check_marks():
    weights={'24':3}
    for point,blocks in marks:
        for label,w,h in blocks:
            i,j,k,l,m=[int(c in label) for c in '12345']
            p=(i-m,k-m,j-l)
            s=next(a for a in p if a)
            assert p==tuple(s*c for c in point) and l-m==s*h
            assert label not in weights
            weights[label]=w
    labels=list('12345')+[''.join(pair) for pair in combinations('12345',2)]
    assert ''.join(str(weights.get(b,0)) for b in labels)=='210001211333010'


def order(f,q):
    shifted=f.subs({x:x+i for x,i in zip(plane,q)})
    return min(sum(m) for m in sy.Poly(shifted,*plane).monoms())


A0=X-Y+Z
B0=3*X*Y-X*Z-3*Y**2+2*Y*Z+Z**2
C0=2*X-Y+Z
U=-3*X*(Y+Z)**2*A0*B0
V=-6*Y*Z*(Y+Z)*A0*C0**2
W=2*Y*Z*C0**2*B0
P=3*x*(u+v)**2+4*u**2*v+6*u*v**2
Q=x*(u+v)*(u-3*v)+2*u**2*v
R=3*x*(u+v)**2+2*u**2*v
S=x*(u+v)+u*v
phi=(-x*(u+v)*(u+3*v)*P,u*v*(u+3*v)*Q,-3*(u+v)*S*Q)


def check_inverse():
    orders=[tuple(order(f,q) for f in (U,V,W)) for q,_ in marks]
    assert orders==[(3,3,3)]*3+[(2,2,2)]+[(1,1,1)]*2+[(1,2,1),(1,1,2)]
    assert sum(min(z)**2 for z in orders)==35
    assert sy.gcd((Y+Z)*A0,B0)==1
    assert all(sy.Poly(f,*plane).is_homogeneous and sy.total_degree(f)==6 for f in (U,V,W))
    assert all(sy.Poly(f,*line).is_homogeneous and sy.total_degree(f)==6 for f in phi)
    inv=dict(zip(line,(U,V,W)))
    # Factor intermediate products to keep the degree-36 check small.
    m,n,k,p,q=(sy.factor(f.xreplace(inv)) for f in (u+v,u+3*v,S,P,Q))
    composed=(-U*m*n*p,V*W*n*q,-3*m*k*q)
    c=sy.factor(composed[0]/X)
    assert c!=0 and all(sy.total_degree(f)<=2 for f,e in sy.factor_list(c)[1])
    for f,y in zip(composed,plane):
        assert sy.factor(f/(c*y))==1
    for (point,blocks),f in zip(marks,(P,Q,R,S,u+3*v,u+v,u,v),strict=True):
        assert sy.total_degree(f)==sum(w for _,w,_ in blocks)
        for h in sy.Matrix(phi).cross(sy.Matrix(point)):
            assert sy.reduced(h,[f],*line,domain=sy.QQ)[1]==0
    print('Profile 210001211333010. Eight marks, degree-six map and inverse, degree-35 divisor verified.')


def check_height():
    xt=a*(t-r)-2*r**2/((r+1)*(r-3))
    sub={x:xt,u:t,v:1}
    p,q,h,s=[f.xreplace(sub) for f in (P,Q,R,S)]
    zero(q.subs(t,r))
    zero(h.subs(t,r)+4*r**2*(r+3)/(r-3))
    H=sy.cancel(p*q*s*(t+3)/(t-r))
    X1,Y1,Z1=[f.xreplace(sub) for f in phi]
    zero(sy.cancel(H/Y1).subs(t,-1)-2/(r+1))
    zero((H/X1).subs(t,0)+3*xt.subs(t,0)/r)
    zero((H/X1).subs(t,r)+(r+3)*sy.diff(q,t).subs(t,r)/(2*r))
    zero(p-2*t*(t+3)-h)
    zero(3*(t+1)*s-t*(t+3)-h)
    L=3-t+3*(r-3)*t*(t+1)/(2*r**2)
    for z,b in [(-1,4),(0,3),(r,(r+3)*(r-3)/(2*r))]:
        zero(L.subs(t,z)-b)
    J=sy.cancel((h*L+2*t*(t+3)**2)/(3*(t+1)*(t-r)))
    assert sy.Poly(J,t).degree()==3
    zero(J.subs(t,0)+3*xt.subs(t,0)/r)
    zero(J.subs(t,-1)-2/(r+1)-(4*r-3)/r**2)
    zero(J.subs(t,r)+(r+3)*sy.diff(q,t).subs(t,r)/(2*r)
         -(r+3)*(a*(r+1)**2*(r-3)-2*r**2)/(r*(r+1)))
    pair={r:sy.Rational(3,4),a:-sy.Rational(8,49)}
    zero((a*(r+1)**2*(r-3)-2*r**2).subs(pair))
    A=t**2-16*t-10
    B=8*t**2-61*t-20
    C=6*t**3-22*t**2-45*t-10
    E=12*t**3-104*t**2-195*t-30
    G=12*t**3-55*t**2-48*t-30
    zero(xt.subs(pair)+4*(2*t-5)/49)
    zero(J.subs(pair)-8*C/49)
    forms=(-4*(t+1)*(t+3)*(2*t-5)*C*E,-2*t*(3*t+4)*A*B*G,
           -49*t*(t+3)*(4*t-3)*A*C,-(t+3)*A*B*E)
    for f,g in zip((J*X1,H+J*Z1,J*Y1,H),forms):
        zero(49**3*f.subs(pair)/16-g)
    print('Height interpolation verified. r=3/4, a=-8/49. The recovered tuple agrees after scaling by 49^3/16.')


if __name__=='__main__':
    check_marks()
    check_inverse()
    check_height()
