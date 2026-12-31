"""Validate the height pattern for the added condition in IDs 19, 21, 22."""

from csv import DictReader
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
root = here.parent
from sympy import Matrix, diag, symbols, expand


def v(label):
    return Matrix([int(i in label) for i in "12345"])


with (root / "data" / "seven183.tsv").open(encoding="ascii") as f:
    cases = [r for r in DictReader(f,delimiter="\t") if r["id"] in {"19","21","22"}]
assert len(cases) == 3
for row in cases:
    outer = [n for n in row["observed"].split(",") if n != row["k"]]
    b = Matrix.hstack(*map(v,[row["k"],outer[-1],row["b"],row["a"],"12345"]))
    first, second = row["simple"].split(",")
    x,y,a,d,_ = b.inv()*v(first)
    assert x*a*d and not y
    U = diag(1,1,x/a,x/d,1)*b.inv()
    x,y,a,d,_ = U*v(second)
    assert a == d == -x and x and not y
    lists = []
    for name in outer:
        x,y,a,d,_ = U*v(name)
        assert y
        lists.append((a+d)/y)
    assert lists == [-1,0,0,0]
    print(row["id"], "outer", ",".join(outer), "c1,c2=1,-1; r+w=", lists)

m,n,c,d,r,z,E,C = symbols("m n c d r z E C")
p = E*C*m*(r-c*z)
q = E*C*n*(r-d*z)
assert expand(d*n*p-c*m*q-(d-c)*m*n*C*E*r) == 0
x,y,u,v=symbols("x y u v")
F=x*v-y*u
Y=x*v+y*u
for letter,sign in [(x,-1),(y,1),(u,1),(v,-1)]:
    assert expand((Y-sign*F).subs(letter,0)) == 0
print("Quartic interpolation and all four signs of the quadratic ratio verified.")
