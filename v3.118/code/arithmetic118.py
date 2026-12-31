"""Bounds, centered coordinates, and a small exact example of the real-root test."""
import limit
from sympy import symbols, Matrix, QQ, Poly, diag, expand, prod, Rational
from math import comb

def check():
    three=2*(8*117-4)-52-12-28
    two=3*three-12-4-16
    B=3*two
    total=3*B
    m=total//2
    assert (three,two,B,total,m)==(1772,5284,15852,47556,23778)
    assert (total//4)//2*2==11888
    print('Stages',three,two,B,total,'orbit bound',m,'rank 14 even bound',11888)
    print('Grid limit',m*m)
    assert m*m==565393284
    # Raw centered coefficients in order A,B,F,H,J,I,L,N,O.
    c=symbols('c0:16')
    z=Matrix(c)
    def parts(y):
        U=[y[0]-y[1],y[3]]
        V=[y[0]+y[1],y[2]]
        for j in (4,8,12):
            U.extend([y[j]-y[j+2],y[j+1]+y[j+3]])
            V.extend([y[j]+y[j+2],y[j+1]-y[j+3]])
        return Matrix(U+V)
    sigma=Matrix([-c[1],-c[0],-c[2],c[3]]+sum(([-c[j+2],c[j+3],-c[j],c[j+1]] for j in (4,8,12)),[]))
    A=parts(z).jacobian(c)
    assert abs(A.det())==128 and parts(sigma)==diag(*([1]*8+[-1]*8))*parts(z)
    print('Reflection diagonalized, absolute determinant',abs(A.det()))
    # Nonzero, negative and nonreal squared parameters, two positive values.
    # This is a test algebra only. It is not the nonic realization algebra.
    t=symbols('t')
    f=Poly((t-2)*(t-5)*(t+3)*(t*t+1),t,domain=QQ)
    assert f.gcd(f.diff()).is_one and f.TC()!=0
    def trace(g):
        return sum((g*Poly(t**j,t,domain=QQ)).rem(f).nth(j) for j in range(f.degree()))
    moments=[trace(Poly(t**j,t,domain=QQ)) for j in range(2*f.degree())]
    def signature(shift):
        A=Matrix(f.degree(),f.degree(),lambda i,j:moments[i+j+shift])
        values=[A[:j,:j].det() for j in range(f.degree()+1)]
        assert all(values)
        return sum(1 if x*y>0 else -1 for x,y in zip(values,values[1:]))
    s1,s2=signature(0),signature(1)
    assert (s1,s2)==(3,1)
    assert s1+s2==2*f.count_roots(0,None)==4
    roots=Poly(f.as_expr().subs(t,t**2),t,domain=QQ)
    assert roots.count_roots()==4
    print('Example only: trace signatures',s1,s2,'positive roots 2, real lifts 4.')

if __name__=='__main__':
    check()
