"""Check the eight cases with three further simple splits by exact linear algebra."""
from collections import Counter
from csv import DictReader
from itertools import combinations
from pathlib import Path

from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from sympy import Matrix, Rational as R

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

# Each column lists three pairs in the order of the simple splits.
X = ((R(-1,3),R(-1,3)),(1,-1),(-1,1))
Xp = (X[0],(-1,0),(0,-1))
Y = ((1,-1),(-3,1),(-1,-1))
Yp = ((-1,0),Y[1],Y[2])
W = ((R(2,3),R(2,3)),(1,R(1,2)),(R(1,2),1))
Wp = (W[0],(0,1),(1,0))
U = ((1,R(1,2)),(2,0),(1,1))
Up = ((0,1),U[1],U[2])
types = {"A": (X,Y), "B": (Xp,Yp), "C": (W,U), "D": (Wp,Up)}
labels = list("12345") + ["".join(p) for p in combinations("12345",2)]
# The following map has kernel equal to the constant vectors.
v = {s: Matrix([int(i in s) - int(j in s) for i,j in zip("1234","2345")])
     for s in labels}


def cols(*names):
    return Matrix.hstack(*(v[i] for i in names))


def coefficients(tag, i, column):
    # With (p,q)=(beta,-alpha), the multiplier of L is -alpha*beta.
    mat = Matrix([[beta,-alpha,-alpha*beta] for alpha,beta in column])
    assert all(mat[j,:2].rank() == 1 for j in range(3))
    assert [j for j in range(3) if mat[j,0]+mat[j,1]==0] == [[0],[2],[1]][i]
    if tag == "C":
        target = [(R(-1,3),R(1,3),1),(-1,0,1),(0,1,1)][i]
        # The equations use the rows (p,q,-h).
        assert mat[:,:2].rank()==2
        assert mat * Matrix([target[0],target[1],-1]) == Matrix.zeros(3,1)
    elif i == 0:
        assert mat.det() != 0
    # Each row can be independently multiplied by a local unit.
    # Use two basis vectors for the units in rows 1 and 2.
    p,q,k = [Matrix([mat[1,j],-mat[2,j]]) for j in range(3)]
    d = -1 if tag in "AB" else 1
    x1,x2 = k-d*q,k+d*p
    if not i:
        t1,t2=Matrix([p[0]+q[0],0]),Matrix([0,-p[1]-q[1]])
        expected={"A":(-t2,-t1),"B":(t1,t2),"C":(-t1,-t2),"D":(t2,t1)}
        assert (x1,x2)==expected[tag]
    else:
        left,right = (x1-3*x2,x2-3*x1) if tag in "AB" else (x2,x1)
        zero,unit=(left,right) if i==1 else (right,left)
        assert zero==Matrix.zeros(2,1)
        assert sum(c!=0 for c in unit)==1


def check(row, tag):
    assert row["method"]=="pending"
    w=dict(zip(labels,map(int,row["profile"]),strict=True))
    a,b=row["a"],row["b"]
    records=row["observed"].split(",")
    assert len(set(records)|{a,b})==7 and len(records)==5
    assert {s for s in labels if w[s]>=2} == set(records)|{a,b}
    assert sum(w.values())==18 and cols(*records).rank()==4
    simple=sorted(s for s in labels if w[s]==1)
    assert len(simple)==4 and all(cols(a,b,i).rank()==3 for i in records+simple)
    meet={s:sorted(t for t in records if cols(a,b,t,s).det()==0) for s in simple}
    x,=[s for s in simple if len(meet[s])==2]
    simple.remove(x)
    assert all(not meet[s] for s in simple)
    inner=meet[x]
    outer=sorted(set(records)-set(inner))
    frame=cols(x,outer[0],b,a).inv()
    heights=(-1,1) if tag in "AB" else (1,R(1,2))
    for t,d in zip(inner,heights,strict=True):
        u=frame*v[t]
        assert u[0] and u/u[0]==Matrix([1,0,d,d])
    normalized={}
    for t in outer+simple:
        u=frame*v[t]
        assert u[1]
        normalized[t]=u/u[1]
    z=[normalized[t][0] for t in outer]
    assert z[0]==0 and z[1]==z[2]!=0
    first,second=types[tag]
    third=tuple(second[j][::-1] for j in (0,2,1))
    for i,t in enumerate(outer):
        z,_,r,l=normalized[t]
        pairs=[]
        for s in simple:
            y,_,u,vv=normalized[s]
            assert z!=y
            pairs.append(((r-u)/(z-y),(l-vv)/(z-y)))
        assert tuple(pairs)==(first,second,third)[i]
        coefficients(tag,i,pairs)


if __name__=="__main__":
    path=Path(__file__).resolve().parents[1]/"data"/"eight175.tsv"
    with path.open(encoding="ascii",newline="") as stream:
        rows=list(DictReader(stream,delimiter="\t"))
    assert len(rows)==16
    tags="ABBBCDDD"
    for row,tag in zip(rows[-8:],tags,strict=True):
        check(row,tag)
    print("Three further simple splits: 8 choices, 24 columns.")
    print("Types",*(f"{k}={n}" for k,n in sorted(Counter(tags).items())))
    print("Zero and nonzero wedge tests passed.")
