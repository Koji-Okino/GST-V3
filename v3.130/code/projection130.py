"""Eliminate R and prove finiteness off D=0 by exact specialization."""
import limit
from math import comb, factorial
from flint import fmpz_poly, fmpz_mat
from rank130 import ring, z, R, t, w, F, G, H, L, P, Q, D, exact
from ratios130 import det, f, h, T, W, m, q, coeff
n = (t*w)**2-3*t*w+1
# The definition below uses a single quadratic in R.
def substitute(a):
    d = int(a.degrees()[1])
    return sum(coeff(a,j)*(2-w)**j*(t-2)**(d-j) for j in range(d+1))
phi = substitute(D)
assert phi==(2-t*w)*(t*(t-2)**2+w*(w-2)**2)-2*(t-2)*(w-2)
X = fmpz_poly([0,1])
def univariate(a):
    p = fmpz_poly()
    for (i,j,k,l),v in a.terms():
        assert i==j==k==0
        p[int(l)]=v
    return p
def interpolate(y):
    # Lagrange product tree at positive integers starting at 7.
    n = len(y)-1
    def tree(i,j):
        if i==j:
            return X-(i+7),fmpz_poly([y[i]*(-1)**(n-i)*comb(n,i)])
        k=(i+j)//2
        a,b=tree(i,k)
        c,d=tree(k+1,j)
        return a*c,a*d+b*c
    v=tree(0,n)[1]
    return exact(v,factorial(n))
def row(a,s):
    b=a.subs({'t':s})
    assert a.degrees()[1]==b.degrees()[1]
    return [univariate(coeff(b,i)) for i in range(a.degrees()[1]+1)]
def section(a,b,s):
    N=int(a.degrees()[3]*b.degrees()[1]+a.degrees()[1]*b.degrees()[3])
    A,B=row(a,s),row(b,s)
    def value(i):
        u,v=(fmpz_poly([c(i) for c in p]) for p in (A,B))
        assert u.degree()==len(A)-1 and v.degree()==len(B)-1
        return u.resultant(v)
    h0=interpolate([value(i) for i in range(7,N+8)])
    assert h0(N+8)==value(N+8)
    return h0
def eliminate():
    assert (f.degrees(),h.degrees())==((0,8,15,13),(0,8,14,14))
    A=[section(f,h,s) for s in range(7,241)]
    assert max(p.degree() for p in A)==183
    out={}
    for i in range(184):
        p=interpolate([a[i] for a in A[:-1]])
        assert p(240)==A[-1][i]
        out.update({(0,0,j,i):v for j,v in enumerate(p.coeffs()) if v})
    E=ring.from_dict(out)
    print('Grid 233 by 217 with extra row and column, bidegree',E.degrees()[2:],len(E),flush=True)
    assert E.degrees()[2:]==(207,183)
    B=exact(E,t**3*w**2*T**22*W**8*q**3*m**9*n**24*phi**2)
    print('Divided resultant',B.degrees()[2:],len(B),flush=True)
    return B
def verify():
    assert phi.degrees()[2:]==(4,4)
    assert all(not (substitute(a)%phi) for a in [f,h])
    print('D, f and h vanish at R=(2-w)/(t-2) modulo phi.')
    s=7
    a,b=row(f,s),row(h,s)
    def minor(y):
        rows=[]
        for p,k in [(a,8),(b,7)]:
            u=[v(y) for v in p]
            rows.extend(([0]*j+u+[0]*(7-j))[1:] for j in range(k))
        return fmpz_mat(rows).det()
    M=interpolate([minor(i) for i in range(7,7+8*13+7*14+1)])
    A=univariate(phi.subs({'t':s}))
    assert M(210)==minor(210)
    print('Degree in w at t=7, phi and Sylvester minor',A.degree(),M.degree(),'gcd',A.gcd(M).degree(),flush=True)
    assert A.degree()==4 and M.degree()==180 and A.gcd(M).degree()==0
    B=eliminate()
    b=univariate(B.subs({'t':s}))
    assert b.degree()==B.degrees()[3]==105 and B.degrees()[2]==114
    k=exact(det(F,G,H),T*W*m**2)
    j=exact(det(F,G,L),T*W*m**2)
    assert [a.degrees()[1:] for a in [k,j]]==[(11,20,20),(10,21,21)]
    r=section(k,j,s)
    print('Additional resultant degree',r.degree(),'gcd degree',b.gcd(r).degree())
    assert r.degree()==365 and b.gcd(r).degree()==0
if __name__=='__main__': verify()
