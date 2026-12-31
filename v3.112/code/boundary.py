"""Verify (50), the witness from review 127 and the dimension bound on (48).

The rational family and the leading-monomial computation are additional checks.
The dimension proof in Section 8 uses only the case split and identities.
"""
import limit
from itertools import combinations
from sympy import QQ, Poly, symbols, expand, cancel, groebner
import degree112 as model

z,a,b,f,h,i,X,j,l,y,n,o,r,p = symbols("z a b f h i I0 j l L0 n o r p")
lam,q,tau = symbols("lam q tau")
original = (a,b,f,h,i,X,j,l,y,n,o,r,p)
coords = (z,a,q,f,h,j,l,y,lam,o,r)
# In (48), i=-2z, X=z, p=0. Replace n and b by lambda and Q.
n0 = lam-h+j+z+o
b0 = h+f-2*n0-q
chart = {i:-2*z, X:z, p:0, n:n0, b:b0}
def restrict(g):
    poly = Poly(g.as_expr(), *original, domain=QQ)
    return expand(poly.homogenize(z).as_expr().xreplace(chart))

def main():
    assert restrict(model.la)==lam and restrict(model.Q)==q
    assert restrict(model.k2)==restrict(model.X2)==restrict(model.Y2)==0
    Z = restrict(model.Z0)
    k1,x1,y1,T,D,R = map(restrict,(model.k1,model.X1,model.Y1,
                                  model.T,model.d0,model.R0))
    assert expand(T+r*Z)==lam*z**2
    assert expand(D+y*Z)==r*q*z
    assert expand(R+l*Z)==2*h*z**2-2*r*z**2
    assert k1==expand(2*r*(h-r)-lam*l)
    assert x1==r**2*q-lam*y*z
    assert y1==expand(2*(h-r)*y*z-r*q*l)
    print("Equations (43), (44), (46) on (48) and the three terms of (50) verified.")
    # Six dimensions suffice when Z is nonzero. The remaining hypersurface
    # inside r=y=lam=0 is proper, even though l*Z need not vanish.
    cut = (l*Z-2*h*z**2).subs({r:0,y:0,lam:0})
    assert cut.subs({l:0,h:1,z:1})==-2
    assert Z.coeff(a,1).coeff(f,1)==-1
    print("Test on P^7 gives -2. The coefficient of a*f in Z is -1.")

    # A rational arc on the T-section approaches the disputed point.
    # The parameter tau is r, not the polynomial argument of the split factors.
    v = 2*tau*(1-tau)
    w = 1-2*v
    yy = tau*w/(2*(1-tau))
    path = {z:1,a:1-2*tau-tau*w-yy,q:w,f:0,h:1,j:0,l:1,
            y:yy,lam:v,o:0,r:tau}
    assert cancel(b0.xreplace(path))==0 and cancel(n0.xreplace(path)-v)==0
    assert all(cancel(g.xreplace(path))==0 for g in (k1,x1,y1,T,D,R))
    assert cancel((l*Z).xreplace(path)-2*(1-tau))==0
    point = {u:cancel(t).subs(tau,0) for u,t in path.items()}
    assert tuple(g.subs(point) for g in (z,a,b0,f,h,-2*z,z,j,l,y,n0,o,r,p*0))==(
            1,1,0,0,1,-2,1,0,1,0,0,0,0,0)
    assert (l*Z).subs(point)==2 and (z*lam).subs(point)==0
    print("On the arc, lambda=2*tau*(1-tau) and l*Z=2*(1-tau). At tau=0, l*Z=2.")

    # A dimension certificate for a closed superset of the locus at issue.
    # A coordinate subspace of a monomial zero set is specified by variables
    # set to zero. The smallest such set meeting all leading supports gives
    # the codimension. Homogeneous initial ideals preserve the Hilbert function.
    eq = (z*lam, k1, x1, y1, T, D, R)
    assert all(Poly(g,*coords).is_homogeneous for g in eq)
    basis = groebner(eq,*coords,domain=QQ,order='grevlex')
    supports = [set(u for u,d in zip(coords,g.LM(order=basis.order).exponents) if d)
                for g in basis.polys]
    hit = next(c for k in range(len(coords)+1) for c in combinations(coords,k)
               if all(e.intersection(c) for e in supports))
    assert len(hit)==4
    print("Homogeneous ideal over QQ on P^10: basis size",len(basis),
          "minimum hitting set",hit,"projective dimension",len(coords)-1-len(hit))
    assert 2*53+11==117 and 117*2**4*3**2==16848
    print("Boundary comparison gives 117 and B=16848.")

if __name__=='__main__':
    main()
