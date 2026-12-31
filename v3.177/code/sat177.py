"""Check the three remaining rows in Proposition 1 and the determinant identities."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from csv import DictReader
from itertools import combinations
from sympy import Matrix, Rational, cancel, expand, symbols

root = Path(__file__).resolve().parents[1]
with (root / "data" / "eight176.tsv").open(encoding="ascii", newline="") as f:
    rows = list(DictReader(f, delimiter="\t"))
with (root / "data" / "five176.tsv").open(encoding="ascii", newline="") as f:
    top = [(r["profile"], r["observed"]) for r in DictReader(f, delimiter="\t")
           if r["bound176"] == "8"]
assert len(rows) == 3 and top == [(r["profile"], r["observed"]) for r in rows]
labels = list("12345") + ["".join(q) for q in combinations("12345", 2)]
# Consecutive differences have kernel the constant vectors.
v = {q: Matrix([int(a in q) - int(b in q) for a, b in zip("1234","2345")])
     for q in labels}
def cols(*names):
    return Matrix.hstack(*(v[q] for q in names))

cases = [
    (("1","23","45"), "12", Rational(1,2), ("13",)),
    (("1","12","2"), "13", 2, ("23","45")),
    (("1","12","2"), "34", 2, ("15","25")),
]
h, g, ast, bst, A, B, H, G, f1 = symbols("h g ast bst A B H G f1")
for index, (row, test) in enumerate(zip(rows, cases, strict=True), 1):
    triple, w, end, equal = test
    a, b = row["a"], row["b"]
    obs = row["observed"].split(",")
    assert triple == tuple(row[k] for k in ("x","s","k"))
    weights = dict(zip(labels,map(int,row["profile"]),strict=True))
    assert {q for q in labels if weights[q] == 1} == {*triple,w}
    assert {q for q in labels if weights[q] == 2} == {*obs,a,b}
    assert sum(weights.values()) == 18 and cols(*obs).rank() == 4
    assert sum(weights[q] for q in labels if cols(a,b,q).rank()==2) == 4
    assert max(sum(weights[t] for t in labels if cols(a,b,q,t).rank()==3)
               for q in labels if cols(a,b,q).rank()==3) >= 8
    inv = cols(triple[0],w,b,a).inv()
    z, y, r, l = inv * v[triple[1]]
    assert y == 0 and z*r*l != 0
    inv = Matrix.diag(1,1,z/r,z/l) * inv
    s = (0,1,end)
    for name, val in zip(triple,s,strict=True):
        t = inv * v[name]
        assert t[0] and t/t[0] == Matrix([1,0,val,val])
    assert inv * v[w] == Matrix([0,1,0,0])
    coordinates = {}
    for name in obs:
        t = inv * v[name]
        assert t[1]
        coordinates[name] = tuple(t/t[1])
    assert tuple(q for q,(_,_,r,l) in coordinates.items() if r==l) == equal
    if index == 1:
        assert all(c[0] for c in coordinates.values())
        assert coordinates["13"][2:] == (-1,-1)
        assert all(coordinates[t][2:] == (-1,0) for t in ("25","34"))
        assert all(coordinates[t][2:] == (0,-1) for t in ("24","35"))
    # Each pair below equals (p_i R_i, q_i R_i).
    pairs = [(g-t*ast,t*bst-h) for t in s]
    for i,j in combinations(range(3),2):
        p,q = pairs[i]
        pp,qq = pairs[j]
        assert expand(p*qq-q*pp - (s[j]-s[i])*(g*bst-h*ast)) == 0
    vand = Matrix([[t**k for t in s] for k in range(3)])
    d = vand.inv() * Matrix([0,0,1])
    total = sum(di*(p*H+q*G-t*f1*(p*B+q*A))
                for di,t,(p,q) in zip(d,s,pairs,strict=True))
    assert expand(total-f1*(ast*B-bst*A)) == 0
    print("Row",index,"basis, heights, three minors and (39) OK")
print("Three plane congruences in (35) OK")

# Universal identity (40) in the parameter coefficient order X^2, XY, Y^2.
X,Y,u,v1,m,z = symbols("X Y u v m z")
a,b,c,d,e,f = symbols("a b c d e f")
A = a*X**2+b*X*Y+c*Y**2
B = d*X**2+e*X*Y+f*Y**2
def star(h):
    return h.subs({X:z,Y:-m})
Q = expand(cancel((u*X+v1*Y)*(star(A)*B-star(B)*A)/(m*X+z*Y)))
coef = [Q.coeff(X,2-j).coeff(Y,j) for j in range(3)]
assert expand(Q-sum(coef[j]*X**(2-j)*Y**j for j in range(3))) == 0
left = Matrix([coef,[d,e,f],[a,b,c]]).det()
syl = Matrix([[a,b,c,0],[0,a,b,c],[d,e,f,0],[0,d,e,f]]).det()
assert expand(left-(u*z-v1*m)*syl) == 0
print("Signed Sylvester determinant identity (40) OK")
