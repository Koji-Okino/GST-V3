"""Three scale tests from the two complementary quotients.
Uses only SymPy.  All symbolic identities are tested over ZZ.
"""
import limit
import sympy as s

u,v,x,p,y,q,r,t=s.symbols('u v x p y q r t')
K=t-1
A,B=t-r*u*p,t-1+r*v*q
I,L=t*K+r*((1-t)*x+t*q), t*K+r*((1-t)*p+t*y)
W,V=r*u**2*x-t,t-1+r*v**2*y
relation=(1+u**2)*x+(1-2*u)*p-(1+v**2)*y-(1-2*v)*q
P=s.cancel((L**2*W+A**2*I*K)/(r*t))
Q=s.cancel((I**2*V-B**2*L*t)/(r*K))
assert s.expand((P-Q).coeff(t,3)-relation)==0
# The correction disappears on the endpoint hyperplane. It preserves
# the values at both endpoints and makes the cubic coefficients equal.
Q=s.expand(Q+relation*t**2*K)
H=s.expand(P-Q)
ell=P.coeff(t,3)
h=H.coeff(t,2)
a,b,c,d=[s.cancel(f.subs(t,i)/r) for f in (H,Q) for i in (0,1)]
j=Q.coeff(t,2)
m=H.coeff(t,1)
Z=s.expand(h*j-ell*m)
# Rows for Q,H,tH at t=0,1 (divided by r), and degrees two, three.
# We use the column order H,Q,tH.
M=s.Matrix([[a,c,0],[b,d,b],[h,j,m],[0,ell,h]])
F=s.expand(h*(d*a-c*b)-ell*a*b)
G=s.expand(Z*a-h**2*c)
J=s.expand((Z+ell*h)*b-h**2*d)
def cf(P,i):return P.coeff(r,i)
phi=s.expand(cf(h,1)*cf(F,0)-cf(b,1)*cf(G,0)+cf(a,1)*cf(J,0))
def check():
    assert s.expand(H-(h*t*K+r*((1-t)*a+t*b)))==0
    assert s.expand(Q-(ell*t**2*K+(j+ell)*t*K+r*((1-t)*c+t*d)))==0
    for g,wt,degree in [(a,2,1),(b,2,1),(c,2,1),(d,2,1),(h,1,1),(ell,1,0),
                        (Z,2,2),(F,5,3),(G,4,3),(J,4,3),(phi,7,0)]:
        poly=s.Poly(g,r,x,p,y,q,u,v,domain=s.ZZ)
        assert poly.degree(r)==degree
        assert all(sum(m[1:5])==wt+m[0] for m in poly.monoms())
    for rows,g in [([0,1,3],F),([0,2,3],G),([1,2,3],J)]:
        block=M[rows,:]
        assert s.expand(block.det(method='berkowitz')-g)==0
    assert s.expand(h*F-b*G+a*J)==0
    common=(1+u**2)*x+(1-2*u)*p
    assert s.expand(cf(h,0)+common)==0
    assert s.expand(cf(Z,0)-(p-2*x)*common)==0
    assert s.expand(cf(c,1)+v**2*x**2*y)==0
    assert s.expand((cf(h,1)*cf(F,3)-cf(b,1)*cf(G,3)+cf(a,1)*cf(J,3)))==0
    assert s.expand(cf(G,0)+common*(x-p)*(u-1)*(p**2*(u+1)-p*x*(3*u+1)+x**2*(u+1)))==0
    def mod(v):return int(v.p)*pow(int(v.q),-1,101)%101
    for values,expected in [
         ((3,1,'122/5','537/10','-92/5','-123/10'),[[45,70,8,37],[2,54,21,60],[0,75,59,53],28]),
         ((3,1,1,2,'3/2',3),[[0,54,50,74],[0,0,96,66],[0,0,87,37],0])]:
        sub=dict(zip((u,v,x,p,y,q),map(s.Rational,values)))
        assert relation.xreplace(sub)==0 and all(sub.values())
        result=[[mod(cf(g,i).xreplace(sub)) for i in range(4)] for g in (F,G,J)]+[mod(phi.xreplace(sub))]
        assert result==expected
        print('F, G, J and degree-seven condition mod 101:',result)
        v0=[mod(cf(w,1).xreplace(sub)) for w in (h,b,a)]
        out=[(v0[0]*f-v0[1]*g+v0[2]*z)%101 for f,g,z in zip(*result[:3])]
        assert out==([28,9,91,0] if result[3] else [0,84,47,0])
        print('Quadratic (with padded final zero):',out)
    print('Three cubic identities, syzygy, weights, and two samples verified.')
if __name__=='__main__':check()
