"""Interpolating the third row from the first two."""
import limit
from itertools import combinations
import sympy as sy


def identities():
    t,u,h,K = sy.symbols('t u h K')
    C = 32*u**2+36*t*u+12*t**2-3
    m,v = -4*u-3*t, -3*u-3*t/2
    assert sy.expand(m*u-m**2/4-(3*(t*t-1)-C)/4) == 0
    assert sy.expand(u*u-v**2-(3*(t*t-1)-C)/4) == 0
    P = h*h-3*t*h*K/4+3*(t*t-1)*K*K/8
    S = h*h-3*t*h*K/8+(18*t*t-27)*K*K/32
    for e,w,f,d in ((-m/2,h/(2*K)-3*t/4,P,8),(v,-h/(3*K)-t/2,S,sy.Rational(32,9))):
        assert sy.cancel(e.subs(u,w)-h/K) == 0
        assert sy.cancel(K**2*C.subs(u,w)-d*f) == 0
        for n in (2,3):
            top = sy.expand(f.subs({h:-t**n/2,K:t**(n-1)}))
            assert sy.degree(top,t)==2*n and top.coeff(t,2*n)==1
    i,j,a,b,x,y,z,w = sy.symbols('i j a b x y z w')
    R,T = sy.Matrix([x,y]), sy.Matrix([z,w])
    for L,expr in ((-2*h*R+i*T,a*i+2*b*h),(-j*R+2*h*T,2*a*h+b*j)):
        assert sy.expand((a*R+b*T).row_join(L).det()-(x*w-y*z)*expr) == 0
    print("Two row identities, monic quartics and sextics, projected directions: PASS")


def det(R,T):
    return R[0]*T[1]-R[1]*T[0]


def finite_test():
    p,r = 97,10
    assert sy.isprime(p) and r*r % p == 3
    a = pow(2,-1,p)
    p3 = (-a,r*a)
    roots,rows = [],[{},{}]
    for t in range(p):
        x,y = t+1,4
        z,w = -a*t+4,-r*a*t+1
        i = (t+1)*x*x+(t-1)*y*y
        j = (t+1)*z*z+(t-1)*w*w
        h = (t+1)*x*z+(t-1)*y*w
        K = -2*pow(r,-1,p)*(x*w-y*z)
        if (8*h*h-6*t*h*K+3*(t*t-1)*K*K) % p:
            continue
        roots.append(t)
        directions = [(-2*h*x+i*z,-2*h*y+i*w),(-j*x+2*h*z,-j*y+2*h*w)]
        for row,L in zip(rows,directions):
            row[t] = (L[1]%p,-L[0]%p,t*det(p3,L)%p)
    assert roots == [14,46,49,58,62,90]
    n,prod = 0,1
    for i in roots:
        for j,k in combinations(roots,2):
            if i in (j,k):
                continue
            A,B,C = rows[0][i],rows[1][j],rows[1][k]
            d = A[2]*det(B,C)+B[2]*det(C,A)+C[2]*det(A,B)
            assert d % p != 0
            prod = prod*d*d % p
            n += 1
    assert (n,prod) == (60,86)
    print("Over F_97 with sqrt(3)=10 the sextic has roots",*roots)
    print(n,"nonzero determinants, product of squares modulo 97 =",prod)


if __name__ == "__main__":
    identities()
    finite_test()
