"""Verify the split rows and the polynomial identities for the missing pair."""
import limit
from itertools import permutations
from flint import fmpz_mpoly_ctx


def exact(f,g):
    q,r=divmod(f,g)
    assert not r and q*g==f
    return q


# Labels 1,...,5 are indexed from zero. The three groups of columns are
# X_i (complementary pairs in 123), Y_i (i4), Z_i (i5).
I=range(3)
blocks=[set(I)-{i} for i in I]+[{i,d} for d in (3,4) for i in I]
assert len(set(map(frozenset,blocks)))==9
ring=fmpz_mpoly_ctx.get(tuple(f'{s}{i+1}' for s in 'XYZLMNUV' for i in I))
X,Y,Z,L,M,N,U,V=[ring.gens()[j:j+3] for j in range(0,24,3)]
factors=X+Y+Z
rows=set()
for i in I:
    j,k=sorted(set(I)-{i})
    values=[]
    for block in blocks:
        a,b,c,d,e=(int(t in block) for t in (i,j,k,3,4))
        A,B,H,P=a-e,a-d,d-e,b+c-d-e
        assert P==(b-e)+(c-d)==(c-e)+(b-d)
        assert 2*a-d-e==A+B
        values.append((A,B,P,A-P,B-P))
        if block==blocks[i]:
            assert (P,a+c-d-e,a+b-d-e,H)==(2,1,1,0)
        if block in (blocks[i+3],blocks[i+6]):
            assert P==-1 and H**2==P**2==1
        assert bool(H)==(3 in block or 4 in block)
        assert (a-d,a-e,e-d,b+c-e-d)==(B,A,-H,P)
    divisors=(X[i]*Z[i]*Y[j]*Y[k],X[i]*Y[i]*Z[j]*Z[k],Y[j]*Y[k]*Z[j]*Z[k],
              X[j]*X[k]*Y[j]*Y[k],X[j]*X[k]*Z[j]*Z[k])
    for column,expected in zip(zip(*values),divisors,strict=True):
        actual=ring.constant(1)
        assert column.count(0)==4
        for q,t in zip(factors,column,strict=True):
            if not t:
                actual*=q
        assert actual==expected
        rows.add(tuple(j for j,t in enumerate(column) if not t))
assert len(rows)==15
A=[X[i]*Z[i]*Y[(i+1)%3]*Y[(i+2)%3]*L[i] for i in I]
B=[X[i]*Y[i]*Z[(i+1)%3]*Z[(i+2)%3]*M[i] for i in I]
P=[N[i]*Y[(i+1)%3]*Y[(i+2)%3]*Z[(i+1)%3]*Z[(i+2)%3] for i in I]
for i,j,k in permutations(I):
    assert exact(P[i]-A[j]-B[k],Z[j]*Y[k])==Y[j]*Z[k]*N[i]-X[j]*Y[i]*L[j]-X[k]*Z[i]*M[k]
    if j<k:
        assert exact(A[i]-P[i],Y[j]*Y[k])-X[j]*X[k]*U[i]==X[i]*Z[i]*L[i]-Z[j]*Z[k]*N[i]-X[j]*X[k]*U[i]
        assert exact(B[i]-P[i],Z[j]*Z[k])-X[j]*X[k]*V[i]==X[i]*Y[i]*M[i]-Y[j]*Y[k]*N[i]-X[j]*X[k]*V[i]
print('Nine split indicators, 15 distinct forced divisors and 12 residual identities verified.')

# Homogeneous interpolation. Work with twice the quadratics and clear
# lambda_i before composition. This needs no ordering of the three roots.
ring=fmpz_mpoly_ctx.get(('T','U','r1','r2','r3','l1','l2','l3'))
T,U,*v=ring.gens()
r,l=v[:3],v[3:]
delta=[T-a*U for a in r]
basis=[l[i]*delta[(i+1)%3]*delta[(i+2)%3] for i in I]
twice=[2*sum(basis)-b for b in basis]
assert sum(twice)==5*sum(basis)
for i,j,k in permutations(I):
    a=l[i]*(r[i]-r[j])*(r[i]-r[k])
    args=(r[i]*U,U,*v)
    assert sum(basis).compose(*args)==a*U**2
    assert twice[i].compose(*args)==a*U**2
    assert twice[j].compose(*args)==2*a*U**2
print('All three interpolation nodes and the sum of the quadratics verified.')

ring=fmpz_mpoly_ctx.get(('b1','b2','b3','Lam','T','U','L','c1','c2','c3','d','gamma','q'))
b1,b2,b3,Lam,T,U,L,c1,c2,c3,d,gamma,q=ring.gens()
b=(b1,b2,b3)
c=(c1,c2,c3)
C=c1*c2*c3
R=Lam*b1*b2*b3
e1=sum(b)
e2=b1*b2+b1*b3+b2*b3
g=[b[(i+1)%3]*b[(i+2)%3]+2*b[i]*(b[(i+1)%3]+b[(i+2)%3]) for i in I]
assert sum(g)==5*e2
for i,j,k in permutations(I):
    assert g[i]==e2+b[i]*(e1-b[i])
    assert g[j]-g[i]==(b[j]-b[i])*b[k]
    assert b[i]*(4*b[i]-3*e1)+g[i]==(b[j]-b[i])*(b[k]-b[i])
    exact(g[j]*g[k]-(4*b[i]-3*e1)*b1*b2*b3,g[i])
    assert exact((4*b[i]-3*e1)**2-(16*e2-8*e1*b[i]+9*e1**2),g[i])==-16
    if j<k:
        for eps in (0,1):
            W,Wp=((U,T),(T,U))[eps]
            # h_j=c_j f_j, 2f_j=Lam*g_j. The following equals
            # 16(P_i^2-H^2), with T=z^2, U=y^2.
            orig=W*(c[i]*c[j]*c[k]*Lam**2*g[j]*g[k])**2-16*Wp*R**2*L**2
            target=W*(C*Lam)**2*(4*b[i]-3*e1)**2-Wp*(4*L)**2
            exact(orig-R**2*target,g[i])
            numerator=W*(C*Lam)**2*(16*e2+9*e1**2)-Wp*(4*L)**2
            exact(target-numerator+8*(C*Lam)**2*W*e1*b[i],g[i])
    # Write d_j=d, d_i=d+gamma*(b_i-b_j). Here T stands for W.
    diff=T*e1*(b[i]-b[j])+g[i]*(d+gamma*(b[i]-b[j]))-g[j]*d
    reduced=exact(diff,b[i]-b[j])
    assert reduced==T*e1+b[k]*d+gamma*g[i]
    assert reduced.compose(q,q,q,*ring.gens()[3:])==3*T*q+q*d+5*gamma*q**2
    assert reduced+b[k]*gamma*b[j]==T*e1+b[k]*d+2*gamma*e2
assert 16*e2+9*e1**2-L**2==17*e1**2-8*sum(z*z for z in b)-L**2
print('Both parities, six cleared square congruences and all ordered cubic subtractions verified.')
print('Common-zero coefficients 3,1,5 and the final sum-of-squares identity verified.')
