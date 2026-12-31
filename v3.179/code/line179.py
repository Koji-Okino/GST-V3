"""Recheck Theorem 4 on a different line and prime by pointwise interpolation."""
from pathlib import Path
from runpy import run_path
from itertools import combinations, combinations_with_replacement
import flint as fl

run_path(str(Path(__file__).resolve().with_name("limit.py")))
p = 2053
assert fl.fmpz(p).is_prime()
def poly(z): return fl.nmod_poly(z, p)
def mat(z): return fl.nmod_mat(z, p)
t = poly([0, 1])
unit = poly([1])
ident = mat([[int(i == j) for j in range(4)] for i in range(4)])
def pencil(a, b, c):
    P, R = poly([1, a, 1]), poly([c, b, 1])
    delta = int(P.resultant(R))
    other = int(P.resultant(poly([c, -b, 1])))
    if not c or not delta or not other:
        return None
    def coefficients(f, g):
        r, s = f % P, g % R
        return [r[0], r[1], s[0], s[1]]
    J = mat([coefficients(-t*t*q, -t*t*s) for q,s in
             [(t,0),(0,t),(-c,1),(t*t,t*t)]]).transpose()
    K = mat([coefficients(2*R*R*sb, P*P*qb) for qb,sb in
             [(-t,0),(0,-t),(-c,1),(t*t,t*t)]]).transpose()
    assert int(J.det()) == (-c*c*(c*c+1)) % p
    assert int(K.det()) == (-8*c*delta**4) % p
    Ki = K.inv()
    N = -Ki*J
    # F = det(K)/c times the characteristic polynomial of -K^{-1}J.
    f = N.charpoly()*((-8*delta**4) % p)
    T = N*((4*delta*delta) % p)
    # Solve (J+kK)v=det(J+kK)e_1 via the characteristic polynomial.
    q = Ki*K.det()
    series = [q]
    for j in (3,2,1):
        series.append(N*series[-1]+q*((int(f[j])*c*pow(int(K.det()),-1,p)) % p))
    assert N*series[-1]+ident*(int(f[0])*c % p)*Ki == ident*0
    v = [poly([int(U[i,0]) for U in reversed(series)]) for i in range(4)]
    return J,K,T,f,v,delta,other

indices = list(combinations_with_replacement(range(4),2))
def coefficients(M):
    return [M[i,j] if i==j else M[i,j]+M[j,i] for i,j in indices]
def residuals(a,b,c,data):
    J,K,T,_,_,delta,other = data
    rows = []
    for i,j in combinations(range(4),2):
        A = mat([[J[i,r] for r in range(4)], [J[j,r] for r in range(4)]])
        B = mat([[K[j,r] for r in range(4)], [-K[i,r] for r in range(4)]])
        rows.append(coefficients(A.transpose()*B))
    U = mat([[1,0,0,-a],[0,0,-c,-1]])
    V = mat([[0,1,0,-b],[0,0,1,-c]])
    L1 = U.transpose()*mat([[2,-a],[-a,2]])*U
    L2 = V.transpose()*mat([[2*c,-b],[-b,2]])*V
    result = []
    for sign,exponent in ((1,2),(-1,3)):
        L = L1 - L2*(4*sign)
        M = T.transpose()*L*T
        det = int(mat(rows+[coefficients(Q) for Q in (L,L*T,M,M*T)]).det())
        factor = 2**13*c**5*delta**8*other**2*(c*c+1)**exponent
        result.append(det*pow(factor,-1,p) % p)
    return result

def padded(a,b,c,data):
    _,_,_,f,(x,y,d,h),_,_ = data
    # h^i times the residue of t^i modulo Q_v, as constant and linear terms.
    powers = [(unit,0),(0,h)]
    for _ in range(2,7):
        powers.append(tuple(c*d*h*r-x*s for r,s in zip(powers[-2],powers[-1])))
    def reduce(z):
        n = len(z)-1
        return [sum(w*h**(n-i)*powers[i][j] for i,w in enumerate(z))
                for j in (0,1)]
    s2 = [d*d,2*d*y,y*y+2*d*h,2*y*h,h*h]
    z = [0]*7
    for i,r in enumerate(s2):
        z[i],z[i+1],z[i+2] = z[i]+c*r,z[i+1]-b*r,z[i+2]+r
    u,w = reduce(z)
    m,n = reduce([0,0,1,a,1])
    g = u*n-w*m
    assert f.degree()==4 and g.degree()<=36
    if not g: return 0
    return int(f.resultant(g)*f[4]**(36-g.degree()))

def interpolate(xs,ys,bound):
    assert len(xs)>bound
    z,product = poly([]),unit
    for x,y in zip(xs[:bound+1],ys[:bound+1]):
        z += product*((y-z(x))/product(x))
        product *= t-x
    assert all(int(z(x))==y for x,y in zip(xs,ys))
    return z

# Pencil entries have degree <=6 on a line, since the coefficient of t^r
# has degree <=6-r before reduction. Thus F has degree <=23 and v <=18.
# G has degree <=12*18+12=228, counting up to 10 factors of c and two
# input coefficients apart from v. The Sylvester bound for B is 1740.
xs,plus,minus,bvals = [],[],[],[]
for u in range(p):
    a,b,c = (u+1)%p,(2*u+3)%p,(3*u+5)%p
    data = pencil(a,b,c)
    if not data or (c*c+1)%p==0:
        continue
    zp,zm = residuals(a,b,c,data)
    xs.append(u)
    plus.append(zp)
    minus.append(zm)
    bvals.append(padded(a,b,c,data))
assert len(xs)==2047
Zp,Zm,B = [interpolate(xs,y,bound) for y,bound in
           [(plus,18),(minus,16),(bvals,1740)]]
print("Prime",p,"regular points",len(xs),"degrees Z+, Z-, B",Zp.degree(),Zm.degree(),B.degree())
print("gcds",Zp.gcd(B),Zm.gcd(B))
assert (Zp.degree(),Zm.degree(),B.degree())==(18,16,687)
assert Zp.gcd(B)==Zm.gcd(B)==unit
for c in (244,1809):
    assert (c*c+1)%p==0
    a,b = 7,11
    _,_,_,f,(x,y,d,h),_,_ = pencil(a,b,c)
    assert f[0]==0 and f.degree()==4
    A,C,D,E = x-a*h,-c*d-h,y-b*h,d-c*h
    for sign in (1,-1):
        l = 2*(A*A-a*A*C+C*C-4*sign*(c*D*D-b*D*E+E*E))
        assert (f//t).gcd(l)==unit
    print("a = 7, b = 11, c =",c,"both cubic gcds 1")
