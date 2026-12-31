"""Additional perturbed solutions off Delta for v3.130 (53)-(54)."""
import limit
from flint import fmpz_mpoly_ctx, fmpz_poly
from itertools import permutations
C=fmpz_mpoly_ctx.get(('u','v','t','w','z'))
u,v,t,w,z=C.gens()
a0,b0=1+u*u+(1-2*u)*t,1+v*v+(1-2*v)*w
A=(u*u-1)*t*t+2*u*(1-u)*t-1
B=(v*v-1)*w*w+2*v*(1-v)*w-1
M,N=u*u*t*(2-t*w)+v*v,v*v*w*(2-t*w)+u*u
X,Y=u*u*A+z*M,v*v*z*B+N
d=2-t+z*(2-w)
Delta=u*u-z*v*v
f=[a0-z*b0,A+z*z*B+2*z*(u*u+v*v-(u+v)*t*w+t+w),X+Y,A*N-z*B*M,a0*Delta+d*X]
C2=fmpz_mpoly_ctx.get(('x','i'))
x,i=C2.gens()
Z0=1+i-x
W=x+1+i
def at(p):
    l=int(p.degrees()[4])
    return sum(c*x**a*(i*x)**b*Z0**e*W**(l-e) for (a,b,_,_,e),c in p.terms())%(i**2+1)
def norm(p):
    q=p.compose(x,-i)
    out=(p*q)%(i**2+1)
    assert out.degrees()[1]==0
    return fmpz_poly([int(out.to_dict().get((j,0),0)) for j in range(out.degrees()[0]+1)])
def gradient(p):
    return [p.derivative(s) for s in ('u','v','t','w','z')]
def det(matrix):
    from math import prod
    n=len(matrix)
    return sum((-1)**sum(p[a]>p[b] for a in range(n) for b in range(a+1,n))*
               prod(matrix[j][k] for j,k in enumerate(p)) for p in permutations(range(n)))
def curves():
    theta=1+v*v*w*w*z*z
    assert all(mon in f[1].monoms() for mon in theta.monoms())
    for h in f:
        assert not at(h)
    test=at(theta)
    assert test==(W**2-x**2*Z0**2)%(i**2+1) and test.degrees()[0]==4
    J=det([gradient(f[k])[1:] for k in (0,2,3,4)])
    assert J.degrees()[4]==4
    assert at(J)==(4*i*x**8*(x-1-i)*(x-1+i)**2*W**2*(x*x+(i-1)*x-2*i)**2)%(i*i+1)
    E=norm(test)
    other=norm((x*Z0*W*at(Delta)*at(J))%(i*i+1))
    assert E==fmpz_poly([4,8,0,4,21,-8,6,-4,1])
    assert E.degree()==8 and E.gcd(E.derivative()).degree()==0 and E.gcd(other).degree()==0
    print('Two curves, four simple torus perturbation points per curve.')


R=fmpz_mpoly_ctx.get(('s','Z'))
s,Z=R.gens()
theta=1+v*v*w*w*z*z
def check(g,a,b,t0,order):
    def val(p):
        return sum(c*a**i*b**j*t0**(k+l)*Z**m for (i,j,k,l,m),c in p.terms())%g
    assert all(not val(p) for p in f+[A,B,M,N])
    assert all(not val(f[k].derivative('z')) for k in (0,2,4))
    def norm(p):
        return p.resultant(g,'s')
    test=norm(val(theta))
    assert test.degrees()[1]==4 and test.gcd(test.derivative('Z')).is_constant()
    def unit(p):
        assert norm(p).gcd(test).is_constant()
    unit(val(Delta)*Z)
    L=[f[k] for k in (0,2,4)]
    U=[[val(q) for q in gradient(p)[:4]] for p in L]
    V=[(-1)**k*det([row[:k]+row[k+1:] for row in U])%g for k in range(4)]
    D=-V[3]
    unit(D)
    assert all(not sum(j*l for j,l in zip(row,V))%g for row in U)
    def bil(p,h,k):
        return sum(h[i]*k[j]*val(p.derivative(r).derivative(t)) for i,r in enumerate('uvtw') for j,t in enumerate('uvtw'))%g
    T=f[3]
    q=bil(T,V,V)
    if order==2:
        unit(q)
    else:
        assert not q
        rhs=[-bil(p,V,V) for p in L]
        Y=[det([row[:k]+[h]+row[k+1:3] for row,h in zip(U,rhs)])%g for k in range(3)]+[0]
        assert all(not (sum(j*l for j,l in zip(row,Y))-D*h)%g for row,h in zip(U,rhs))
        third=sum(V[j]*bil(T.derivative(r),V,V) for j,r in enumerate('uvtw'))
        p3=(D*third+3*bil(T,V,Y))%g
        unit(p3)
    print('Line modulus',g,'theta norm',test,'four points of transverse order',order)
def verify():
    curves()
    check(s**2+1,1-s,1+s,s**0,2)
    check(s**2-s-1,s,s,s,3)
    print('Directions',860-98-8-4*2-4*3)
if __name__=='__main__': verify()
