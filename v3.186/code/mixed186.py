"""Formal residue coefficient identities and mixed cubic tests."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from sympy import symbols, diff, expand, cancel, Matrix
from math import gcd, comb


def symbolic():
    a,b,h,g=symbols("a b h g")
    c=1-a-b
    nodes=[-(b*h+c*g)/a,h,g]
    quad=[sum(nodes)**2,sum(x**2 for x in nodes),
          sum(w*x**2 for w,x in zip([a,b,c],nodes))]
    def coeff(p,i,n):
        return expand(p).coeff(h,i).coeff(g,n-i)
    det=Matrix([[coeff(p,i,2) for i in range(3)] for p in quad]).det()
    assert cancel(det+2*(a-b)*(a-c)*(b-c)/a**3)==0
    x=b*h+c*g
    M2=b*h**2+c*g**2
    M3=b*h**3+c*g**3
    mixed=Matrix([[coeff(p,i,3) for i in [1,2]] for p in [x**3,x*M2]])
    assert expand(mixed.det()-3*b**2*c**2*(c-b))==0
    for p in [x**3,x*M2,M3]:
        assert expand((c*diff(p,h)-b*diff(p,g)).subs(h,g))==0
    print("Quadratic and mixed cubic determinants, diagonal derivatives verified")


def coefficient(e,m,i):
    # [u^(e-1) v^(m-1)] u^i v^(e+m-i) / (u-v)^2
    return max(i-e,0)


def main():
    symbolic()
    rows=tests=0
    for e in range(5,18):
        for m in range(e+1,32):
            r=e+m
            if gcd(e,m)>1 or e*m-2*r<=m:
                continue
            rows+=1
            def L(i):
                return coefficient(e,m,i)
            for j in range(1,r+1):
                for i in range(r-j+1):
                    left=i*L(i+j)+(r-j-i)*L(i)
                    right=(e+1-j)*L(i+j)+(m+1-j)*L(i)+2*sum(L(i+k) for k in range(1,j))
                    assert left==right
                    tests+=1
            # Use the raw moments x, M2, M3 scaled by em, so all
            # three columns after scaling have integer entries.
            B=[]
            for i in range(r-8):
                def test(k):
                    v=i+k+2
                    return L(v+2)-2*L(v+1)+L(v)
                B.append([sum(comb(3,k)*e**k*m**(3-k)*test(k) for k in range(4)),
                          m*m*test(0)+m*e*(test(1)+test(2))+e*e*test(3),
                          m*test(0)+e*test(3)])
            assert Matrix(B).rank()==3
    print("Mixed pairs",rows,"residue identities",tests,"all cubic ranks three")


if __name__=="__main__":
    main()
