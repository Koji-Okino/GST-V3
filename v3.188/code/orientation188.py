"""A second exact calculation for Section 3 in the variable b, using rational evaluations."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mat
from math import gcd, comb
p=Poly([0,1])

def determinant(a,b):
    # E=(1+z+p*z^2)^(a/b), via the two-step differential recurrence.
    E=[Poly([1]),Poly([Q(a,b)])]
    for j in range(2,a+3):
        E.append((E[-1]*(Q(a,b)+1-j)+p*E[-2]*(Q(2*a,b)+2-j))/j)
    def translate(n):
        return sum((E[j]*comb(a-j,n-j)*Q(-1,b)**(n-j) for j in range(n+1)),Poly([]))
    rows=[E[3]*translate(2)**(a-3)*translate(3)]
    bound=2*a
    for k in range(a+1,a+3):
        for i in range((2*a-k)//2+1):
            rows.append(E[k]*p**i)
            bound+=k
    mat=fmpq_mat([[f[j] for j in range(a+1)] for f in rows])
    return bound,mat.det()*b**bound

for a,degree in zip(range(5,9),(31,42,54,68)):
    n=determinant(a,1)[0]
    vals=[determinant(a,b)[1] for b in range(1,n+2)]
    f=Poly([])
    multiplier=Poly([1])
    for b in range(1,n+2):
        f+=multiplier*vals[0]
        vals=[y-x for x,y in zip(vals,vals[1:])]
        multiplier=multiplier*Poly([-b,1])/b
    assert f(n+2)==determinant(a,n+2)[1]!=0
    assert next(j for j in range(n+1) if f[j])==n-degree
    roots=sorted(int(z) for z,_ in f.numer().roots() if z>a)
    assert roots==[2*a] and all(gcd(b,a)>1 for b in roots)
    print('a',a,'bound',n,'points',n+1,'integer roots b>a',roots,'admissible 0')
