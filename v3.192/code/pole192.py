"""Rational checks of the moving pole in Section 2 and the integer bounds."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as Q, fmpq_poly as Poly
from math import comb

def product_series(nodes,alpha,end):
    # Product of (1+nodes[i]*t)^alpha[i], through t^end.
    out = Poly([1])
    for z,a in zip(nodes,alpha,strict=True):
        w = [Q(1)]
        for j in range(1,end+1):
            w.append(w[-1] * z * (a-j+1) / j)
        out = (out * Poly(w)).truncate(end+1)
    return out

def mean(v,b):
    return sum(x*p for x,p in zip(v,b,strict=True))

def coefficients(z,b,n):
    return [Q(1), Q(0)]+[(-1)**r*mean([x**r for x in z],b) for r in range(2,n+1)]

def jet(t,z,dt,dz,b,n):
    c = coefficients(z,b,n)
    f = Poly(list(reversed(c)))
    return (f(t), f.derivative()(t)*dt +
            sum((-1)**r*r*t**(n-r)*mean([x**(r-1)*v for x,v in zip(z,dz)],b)
                for r in range(2,n+1)))

def test(n,q,w):
    b = [Q(n+2,2*n+2)]+[Q(1,2*n+2)]*n
    alpha = [q*v for v in b]
    raw = [Q(j*j+j) for j in range(n+1)]
    z = [r-mean(raw,b) for r in raw]
    u = 1/w
    Z = [v/(1-u*v) for v in z]
    mu = mean(Z,b)
    nodes = [x-mu for x in Z]
    # Differentiate in u at a regular point independently of the centered action.
    t = Q(-7,3)
    U = t/(1-u*t)
    X = U-mu
    h = mean([p*p for p in Z],b)
    f,df = jet(X,nodes,U*U-h,[p*p-h for p in Z],b,n)
    y2 = mean([p*p for p in nodes],b)
    g,dg = jet(X,nodes,X*X-y2,[p*p-y2 for p in nodes],b,n)
    assert f==g and df+(q+2)*U*f==dg+(q+2)*X*g+(2*n+q+2)*mu*g
    # Local variable v=T-w. Then U-mu=(-w*w+(-w-mu)*v)/v.
    N = q+n+1
    c = coefficients(nodes,b,n)
    Y = Poly([-w*w,-w-mu])
    v = Poly([0,1])
    P = sum(a * Y**(n-j)*v**j for j,a in enumerate(c))
    local = product_series([1/(w-p) for p in z],alpha,N)
    left = (-w)**(q+2)*(P*local)[N]
    far = product_series([-p for p in nodes],alpha,N)
    R = sum(a*far[N-j] for j,a in enumerate(c))
    assert R and left == -(u**q)*R
    original = product_series([-p for p in z],alpha,N)
    assert sum(a*original[N-j] for j,a in enumerate(coefficients(z,b,n)))

for n in range(1,7):
    for q in (37,43):
        for w in (Q(73),Q(-61),Q(101,2)):
            test(n,q,w)
print('36 exact checks: motion derivative, nonzero residues and local sign.')

for n in range(1,101):
    for a in range(1,n+1):
        cost = sum(n+l+1+max(0,l-a) for l in range(1,n+1))-comb(n,2)
        assert cost == n*(n+2)+comb(n-a+1,2)
    B = n*(n+2)+comb(n-1,2)
    U = n+9*(B-1)**2//16
    assert U>=max(B,n+2*(B-2))
    if n<8:
        print('h B U',n+1,B,U)
    for d in range(2,n+1):
        l = n//d
        c = l*(l+2)+comb(l-1,2)
        assert B-1>=d*(c-1) and U>=d*(l+9*(c-1)**2//16)
    for j in range(1,101):
        u = n+1
        k = u*(j+1)
        w = 2*n+j*(2*n+1)*u+comb(j,2)*(u*u+u%2)
        assert 9*k*k-16*w==(j-3)**2*u*u+16*(j-2)*u+32-8*j*(j-1)*(u%2)>=0
print('All 5050 cost sums and 10000 conductor identities in the stated sample agree.')
