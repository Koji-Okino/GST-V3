"""Additional checks of the fifth tail, the two minors and the row 6 trace."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from sympy import QQ
from sympy.polys.rings import ring


def fifth():
    # Work in polynomial coordinates c=1/a and individual nodes x,y,v.
    # X,Y stand for F_0 and c F_1. F[j] stores c^j F_j from (33).
    R, c, n, x, y, v, X, Y = ring("c,n,x,y,v,X,Y", QQ)
    F = [X,Y]
    for j in range(2,6):
        t = n+j
        F.append(((t-1)*c-1)*(x+y)*F[-1] + (2+(2-t)*c)*c*(t-1)*x*y*F[-2])
    V = [0] + [F[j]-c*(n+j)*v*F[j-1] for j in range(1,6)]
    # Compute (-1)^j b_j using the power sums (24).
    E = [R.one]
    for j in range(1,5):
        E.append(sum((-1)**(i-1)*(x**i+y**i+c*v**i)*E[j-i]
                     for i in range(1,j+1))/j)
    _, l, b, d, f = E
    # Coefficients from the vector in Section 4 multiplied by c^(7-j).
    P = (2-n*c)*(n+2)*(n+3)*(n+4)*(2-(n+1)*c)
    Q = -2*(n+3)*(n+4)*(1-(n+1)*c)*(2-(n+1)*c)
    Z = 4*n+6-(2*n*n+6*n+9)*c+(2*n+3)*c**2-(n*n+3*n)*c**3
    coef = [0,
            c**2*P*(2*c*(1+c)*f+2*c*(2-c)*d*l+(1-c)*(2-c)*b*b),
            c*Q*(3*c*d+(2-c)*b*l),
            (n+4)*(-2*c*Z*b+(1+c)*(1-n*c)*(2-c)*(1-(n+3)*c)*l*l),
            4*(1+c)*(n+2-(n*n+4*n+1)*c)*l,
            n*(1+c)*(2+c)]
    assert not sum(V[j]*coef[j] for j in range(1,6))
    print('Fifth tail verified in Q[c,n,x,y,v,X,Y] after scaling by c^7.')


def trace():
    # Reduce g(x)=(1/x-2)v(x) modulo x^2+16x+64+H, then take
    # the trace: Tr(1)=2 and Tr(x)=-16. This includes H=0 by continuity.
    from sympy import Poly, symbols, cancel, invert, Integer
    H, x = symbols('H x')
    field = QQ.frac_field(H)
    def poly(expr):
        return Poly(expr, x, domain=field)
    f = poly(x*x+16*x+64+H)
    num = poly((x-2)*(2*x-1)**2)
    den = poly(27*x*(2*x+1)*(x+2))
    g = (num*invert(den, f)).rem(f)
    pair = 2*g.nth(0)-16*g.nth(1)
    p = -16+16/(64+H)
    def level(z):
        return -(z-2)*(2*z-1)/(27*(2*z*z+15*z+42))
    total = cancel((p-2)*level(p)+22*level(Integer(-20))+pair)
    P = 1224*H**4+357976*H**3+39642955*H**2+1957373160*H+36200632320
    D = 7317*(H+36)*(4*H+225)*(157*H**2+19704*H+618240)
    assert not cancel(total*D-200*P)
    assert all(k > 0 for expr in (P,D) for k in Poly(expr,H).all_coeffs())
    print('Quadratic trace and positivity of both polynomials in (42) verified.')


fifth()
trace()
# Exact interpolation. In (35) multiply each column by a^(4-j).
# Degree bounds per column are 3 in a and j in n, hence 21 and 14.
# For (36) clear both factors of h_i h_(i-1) in each column.
# Each cleared column has n-degree <= 2 and c-degree <= 2 plus
# the degree of its multiplying polynomial, giving bounds 8 and 13.
from flint import fmpq_mat as Matrix, fmpq as Q
from collections import defaultdict
from math import prod, factorial

def first(a,n):
    # V indexed by (coordinate of F_i, power of p, power of v).
    # The missing degree is filled by s.
    F=[{(0,0,0):1},{(1,0,0):1}]
    for j in range(2,5):
        k=n+j
        D=defaultdict(int)
        for h,x in F[j-1].items(): D[h]+=(k-1-a)*x
        for (i,r,w),x in F[j-2].items(): D[i,r+1,w]+=(2*a+2-k)*(k-1)*x
        F.append(D)
    def col(j,*factors):
        k=n+j
        D=defaultdict(int,F[j])
        for (i,r,w),x in F[j-1].items(): D[i,r,w+1]-=k*x
        for l in factors:
            A=defaultdict(int)
            # a^l times (-1)^l b_l by binomial theorem
            for (i,r,w),x in D.items():
                for h in range(min(l,2)+1):
                    v=l-h
                    mul=Q(prod(1-t*a for t in range(v))*a**h,factorial(v))
                    A[i,r+(h==2),w+v]+=mul*x
            D=A
        return [D[k] for k in [(0,1,0),(0,2,0),(1,0,0),(1,1,0),(0,1,1),(1,1,1),(0,1,2)]]
    det=Matrix([col(1,3),col(1,2,1),col(1,1,1,1),col(2,2),col(2,1,1),col(3,1),col(4)]).det()
    rhs=-(a-1)*(2*a-n)**2*(3*a-n)*(4*a-n)*(n+1)**4*(n+2)**2*(n+3)*a**10
    assert 2*det==rhs

def second(c,n):
    # T_i multiplied by (i-1-c)(i-2-c), kept through degree 2 in u_1,u_2
    def col(i,l,s,p,s2):
        a=(i-1-c)*(i-2-c)
        b=-i*(i-2-c)
        d=i*(i-1)
        return [l*a,s*a+l*b,p*a+l*d,s2*a+s*b]
    det=Matrix([col(n+2,1,0,0,0),col(n+1,c,1,0,0),col(n,c*c,2*c,0,1),col(n,Q(c*(c-1),2),c,1,0)]).det()
    rhs=-n*n*(n-1)*(n+1)*(2*c-n+1)*(2*c-n+2)*(3*c-n+1)*(c-n+2)
    assert det==rhs

for a in range(1,23):
    for n in range(1,16):first(a,n)
for c in range(1,15):
    for n in range(1,10):second(c,n)
print("7x7 determinant matched on 22 x 15 points and 4x4 determinant matched on 14 x 9 points.")
