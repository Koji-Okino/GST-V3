"""Exact small-degree tests of diagonal division, including simultaneous roots.

These examples supplement the general homogeneous argument of Corollary 3.
"""
import limit
from flint import fmpz_poly as Poly, fmpz_mat as Matrix
from itertools import permutations
from math import prod


def det(rows):
    size = len(rows)
    assert all(len(r)==size for r in rows)
    return sum((-1)**sum(pi[i]>pi[j] for i in range(size) for j in range(i)) *
               prod(r[k] for k,r in zip(pi,rows,strict=True))
               for pi in permutations(range(size)))


def check(raw):
    m,n=len(raw)-1,len(raw[0])-1
    v=Poly([0,1])
    a=list(map(Poly,raw))
    b=[Poly(list(row)) for row in zip(*raw,strict=True)]
    powers=[v**i for i in range(m+n)]
    zero=Poly([])
    rows=[]
    for f,d in ((a,n),(b,m)):
        for k in range(d):
            rows.append([zero]*k+f+[zero]*(d-1-k))
    D=sum(g*p for g,p in zip(a,powers))
    R=det(rows)
    assert D and R and not R%D
    quotient=R//D
    assert quotient.degree()<=m*m+n*n-m-n
    replaced=[row.copy() for row in rows]
    for row in replaced:
        numerator=sum(g*p for g,p in zip(row,powers,strict=True))
        assert not numerator%D
        row[0]=numerator//D
    assert det(replaced)==quotient
    # All three pairs (1,1), (1,2), (2,1) are roots by construction.
    assert D(1)==quotient(1)==quotient(2)==0
    B=Matrix([[g(1) for g in row] for row in replaced])
    diff=Matrix([[2**k-1] for k in range(m+n)])
    assert not (B*diff) and diff
    return D.degree(),R.degree(),quotient.degree()


if __name__=='__main__':
    assert 322**2+326**2==209960 and 209960-648==209312
    assert 212+3==215 and 215//8==26
    # F=(u-1)(u-2)+3(v-1)(v-2)+(u-1)(v-1)*L, L of bidegree (1,2).
    # Also test the reciprocal charts at the diagonal point u=v=1.
    from math import comb
    for c in (1,3,5,7):
        raw=[[8,-9,3,0],[-3,0,0,0],[1,0,0,0]]
        for i,j,z in [(0,0,2),(1,0,-4),(0,2,1),(1,2,c)]:
            for a in range(2):
                for b in range(2):
                    raw[i+a][j+b]+=(-1)**(a+b)*z
        assert check(raw)==(5,13,8)
        assert check([list(row) for row in zip(*raw)])==(5,13,8)
        # Homogeneous change u -> 2-1/u, v -> 2-1/v preserves 1 and
        # moves the old point 2 to infinity. The reciprocal chart recovers it.
        def matrix(d):
            return Matrix([[comb(j,d-i)*(-1)**(d-i)*2**(j-d+i) if j>=d-i else 0
                            for j in range(d+1)] for i in range(d+1)])
        changed=matrix(2)*Matrix(raw)*matrix(3).transpose()
        assert sum(changed[2,j] for j in range(4))==0
        assert sum(changed[i,3] for i in range(3))==0
        assert changed[2,3]!=0
    print("Eight exact diagonal divisions with simultaneous off-diagonal roots agree.")
    print("Four coordinate changes with off-diagonal roots at infinity verified.")
    print("Degree arithmetic 209960 - 648 = 209312 and floor(215/8) = 26.")
