"""Construct the three projection curves from the four original quadratics."""
from records136 import curves
from one135 import (split, exact, t, w, z, R, K, G, H, T, W, m, n, q,
                    rows, compute, reduce, vtable, recover, sym)
from flint import fmpz_mat, nmod_poly

def row():
    a,b,c = split(G,0)
    d,e,f = split(H,0)
    result = []
    for h in (a*f-c*d,b*f-c*e):
        h = exact(h,R*K)
        col = split(h,1)
        assert len(col) == 7
        result.extend(col)
    assert len(result) == 14
    return result

def second(M):
    M = M[:]
    M[8] = row()
    a,b = [sum(max(int(f.degrees()[k]) for f in r) for r in M) for k in (2,3)]
    assert (a,b) == (154,154)
    mat = [[vtable(f,a,b) for f in r] for r in M]
    Z = fmpz_mat(a+1,b+1)
    for i in range(a+1):
        for j in range(b+1):
            Z[i,j] = fmpz_mat([[h[i,j] for h in r] for r in mat]).det()
    X = recover(Z)
    assert X.degrees()[2:] == (131,131)
    for i,j in [(162,163),(-5,-11)]:
        assert X(0,0,i,j) == fmpz_mat([[f(0,0,i,j) for f in r] for r in M]).det()
    phi = (2-t*w)*(t*(t-2)**2+w*(w-2)**2)-2*(t-2)*(w-2)
    V = exact(X,t**2*w**2*T**13*W**13*m**18*q**2*n**14*phi**2)
    print('Second determinant: grid 155 by 155, bidegree (131,131).')
    print('Exact quotient has content',V.content(),'and',len(V),'terms.')
    assert V.degrees()[2:] == (60,60) and len(V) == 2939
    assert V.compose(z,R,w,t) == V
    return V.primitive()[1]

if __name__ == '__main__':
    M = rows()
    B = reduce(compute(M))
    other = B.compose(z,R,w,t)
    C,E = sym(exact(B-other,t-w)),sym(B+other)
    assert C.compose(z,R,t+w,t*w) == exact(B-other,t-w)
    assert E.compose(z,R,t+w,t*w) == B+other
    Y = sym(second(M))
    assert (C,E,Y) == curves()
    for name,f in zip('CEY',(C,E,Y)):
        print(name,'degrees', *map(int,f.degrees()[2:]),int(f.total_degree()),'terms',len(f))
    P = 1000003
    a,b = [nmod_poly([int(v(0,0,0,97))%P for v in split(f,2)],P) for f in (C,E)]
    assert (a.degree(),b.degree()) == (35,36) and a.gcd(b) == 1
    print('Full degrees and gcd 1 at d=97 modulo 1000003.')
