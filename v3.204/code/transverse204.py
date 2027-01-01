"""Exact transverse witnesses at weights 7 through 10.

Relative masses are 1,1,a,c. The outer node of mass one stays a distance
h from the mean of the triple. In the triple we set the second raw
coordinate to L and the first to L*x by homogeneity. I[j] is the jth
centered moment of the triple. The parameter w integrates from zero to
one after multiplying the integrand by Y, its upper endpoint.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from itertools import permutations
from math import prod
from flint import fmpz_mpoly_ctx

R = fmpz_mpoly_ctx.get(("a","c","x","w","h"))
A,C,x,w,h = R.gens()
S = fmpz_mpoly_ctx.get(("a","c"))
a,c = S.gens()


def relation(t):
    X = t[1]
    return (X**5-2*(A+2)*X**3*t[2]+2*(3*A+1)*X**2*t[3]
            +(A**2+A+3)*X*t[2]**2-A*(A+7)*X*t[4]
            -2*(A**2+1)*t[2]*t[3]+2*A*(A+1)*t[5])


def coefficients(poly, outer, cols):
    # Exact integration from 0 to 1 in w, scaled by lcm(1,...,9).
    data = {k:{} for k in cols}
    for (i,j,k,l,t),v in poly.terms():
        if t!=outer or k not in data:
            continue
        assert l<=8 and 2520%(l+1)==0
        data[k][i,j] = data[k].get((i,j),0)+v*(2520//(l+1))
    return [S.from_dict(data[k]) for k in cols]


def minor(basis, poly, outer, cols, scale):
    rows = [coefficients(f,0,cols) for f in basis]
    rows.append(coefficients(poly,outer,cols))
    n = len(rows)
    assert n==len(cols)
    out = 0
    for p in permutations(range(n)):
        inv = sum(p[i]>p[j] for j in range(n) for i in range(j))
        out += (-1)**inv*prod(row[k] for row,k in zip(rows,p))
    return out/(2520**n//scale)


def main():
    for t in (A,1):
        assert not relation([x**j+t for j in range(6)])
    print("Degree-five relation vanishes on the mixed and pure branches")
    L = 1+A+C
    Y = x+A
    d,z,u = L*x-Y,L-Y,-Y
    I = [d**j+A*z**j+C*u**j for j in range(8)]
    assert not I[1]
    T = [(h+w*Y)**j+(d+w*Y)**j+A*(z+w*Y)**j+C*(u+w*Y)**j
         for j in range(6)]
    Z = relation(T)*Y
    b5 = [I[2]*I[3],I[5]]
    b7 = [I[2]**2*I[3],I[3]*I[4],I[2]*I[5],I[7]]
    d5 = (a**3*c*(c+1)*(a-1)*(a-2)*(a-3)*(a+c+2)*
          (2*a-1)*(3*a-c-1)*(a+c+1)**10)
    d7 = ((c-1)*(c+1)*(a-3)*(a-2)*(a-c)*(a+c)*(a+c-1)*
          (2*a-1)*(5*a-c-1)*(a*a+a*c+3*a-19*c+2)*
          (a-1)**2*c**3*a**6*(a+c+1)**24)
    for j in (1,2):
        assert minor(b5,Z*T[1]**j,j+1,[0,2,3],3)==-j*d5
        print("Weight",6+j,"transverse degree 5 determinant verified")
    F = Z*(T[1]**3-3*T[1]*T[2]+2*T[3])
    assert not minor(b5,F,4,[0,2,3],3)
    assert minor(b7,F,2,[0,2,3,4,5],5)==d7
    print("Weight 9 transverse degree 5 zero and degree 7 determinant verified")
    M = a+c+2
    assert a**2+a*c+3*a-19*c+2 == a*(M+20)-19*M+40
    for m in range(5,41):
        if 40%m==0:
            assert m*(m+20)<4*(19*m-40)
    print("Remaining quadratic factor has no admissible zero")
    # Compute 2 M^2 p3 F7 - (M-2) M p2 F8 using centered four-node moments.
    P2 = (L+1)*I[2]+L*h**2
    P3 = (L+1)**2*I[3]-3*(L+1)*h*I[2]+L*(L-1)*h**3
    Q = Z*(2*P3*T[1]-(L-1)*P2*T[1]**2)
    B = a*c*(M*M-17*M-12)+2*M*(M-1)*(M-2)
    d10 = ((c-1)*(c+1)*(a-3)*(a-2)*(a-c)*(2*a-1)*(5*a-c-1)*
           (a-1)**2*M**2*c**3*a**5*(M-1)**24*B)
    assert not minor(b5,Q,5,[0,2,3],3)
    assert minor(b7,Q,3,[0,2,3,4,5],3)==-2*d10
    for m in range(5,10):
        v = 17*m+12-m*m
        assert 0<v<100
        for n in range(4,10):
            if v%(n*n)==0:
                assert (m,n)==(5,6) and m*n-2*m-3*n<=max(m,n)
    t = M-10
    assert ((M-2)*(M*M-17*M-12)+8*M*(M-1)==
            t**3+19*t**2+94*t+64)
    print("Weight 10 transverse degree 5 zero and degree 7 determinant verified")


if __name__=="__main__":
    main()
