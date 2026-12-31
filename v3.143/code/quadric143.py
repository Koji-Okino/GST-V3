"""Quadratic-field jet matrices for the nine even split points."""
import limit
from flint import fmpz_mat
from math import comb

# Coordinates are a+b sqrt(5). All operations in Z[sqrt(5)].
zero=(0,0)
one=(1,0)
def add(x,y):
    return (x[0]+y[0],x[1]+y[1])
def scale(n,x):
    return (n*x[0],n*x[1])
def mul(x,y):
    a,b=x
    c,d=y
    return (a*c+5*b*d,a*d+b*c)
def power(x,n):
    out=one
    for _ in range(n):
        out=mul(out,x)
    return out
def positive(x):
    a,b=x
    if b>=0:
        return a>=0 and x!=zero or a<0 and 5*b*b>a*a
    return a>0 and a*a>5*b*b

points=[(int(i==0)+1,int(i==1)+1,int(i==2)+1,0) for i in range(3)]
points+=[(int(i==0),int(i==1),int(i==2),h) for h in [-1,1] for i in range(3)]
matrix=fmpz_mat([[x[i]*x[j] for i in range(4) for j in range(i,4)] for x in points])
assert matrix.rank()==9
def node(p,q,r,h):
    a=(5*(p+h)-3*(q+r),0)
    b=(4*q-6*r,-2*r)
    c=(-4*q+6*r,-2*r)
    d=(5*(p-h)-3*(q+r),0)
    assert mul(a,d)==mul(b,c)
    assert 5*h*h-5*(p*p+q*q+r*r)+6*(p*q+p*r+q*r)==0
    def coord(t,u,v,w):
        if t==u==zero:
            t,u=v,w
        den=add(t,scale(7,u))
        assert den!=zero
        return u,den
    return coord(a,c,b,d),coord(a,b,c,d)
nodes=[node(*x) for x in points]


def jets(m,n):
    # Coefficients of (s-s0)^a (t-t0)^b multiplied by X^m Y^n.
    # The point is (s0,t0)=(x/X,y/Y). This common multiplier is nonzero.
    result=[]
    for (x,X),(y,Y) in nodes:
        loc=[]
        for a,b in [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2),(0,3),(3,0),(1,2),(2,1)]:
            def value(i,j):
                if i<a or j<b:
                    return zero
                l=mul(power(x,i-a),power(X,m-i+a))
                r=mul(power(y,j-b),power(Y,n-j+b))
                return scale(comb(i,a)*comb(j,b),mul(l,r))
            loc.append([value(i,j) for i in range(m+1) for j in range(n+1)])
        result.append(loc)
    return result


def expand(rows):
    # Each scalar is represented by its 2 by 2 multiplication matrix.
    out=[]
    for row in rows:
        out.extend([[u for a,b in row for u in (a,5*b)],
                    [u for a,b in row for u in (b,a)]])
    return fmpz_mat(out)


def evaluate(row,z):
    out=zero
    for (a,b),(c,d) in zip(row,zip(z[::2],z[1::2]),strict=True):
        out=add(out,mul((a,b),(c,d)))
    return out

print("Evaluation of ten quadrics at nine points has rank 9.")
print("m n columns rank nullity over Q(sqrt(5))")
for m in range(1,9):
    n = 9-m
    J = jets(m,n)
    M = expand([row for L in J for row in L[:3]])
    K, count = M.nullspace()
    cols = (m+1)*(n+1)
    rank = min(27,cols)
    assert M.ncols()==2*cols and M.rank()==2*rank
    assert count==2*(cols-rank)
    print(m,n,cols,rank,count//2)
    if m in (3,6):
        z = K.transpose().tolist()[0]
        assert any(z) and M*fmpz_mat([z]).transpose()==fmpz_mat(54,1)
        for j,L in enumerate(J):
            A,B,C = [evaluate(row,z) for row in L[3:6]]
            discr = add(mul(B,B),scale(-4,mul(A,C)))
            assert discr!=zero and positive(discr)==(j>=3)
        print("Discriminants in point order: ---++++++")
    if m in (4,5):
        for L in J:
            # Ranks of the jet maps restricted to the three-dimensional kernel.
            assert (expand(L[3:6])*K).rank()==4
            assert (expand(L[3:])*K).rank()==6
        print("Ranks on the kernel through orders 2 and 3: 2 and 3 at all nine points.")
