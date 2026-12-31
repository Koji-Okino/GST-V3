"""Exact interpolation over Q(sqrt(5)), followed by tests over F_10009."""
import limit
from witness import Q, Matrix, add, mul, inverse, elt, nodes, row, dot
from flint import fmpz, nmod_poly as UP, nmod_mpoly_ctx, nmod_mat
from itertools import combinations

p, root = 10009, 4070
assert fmpz(p).is_prime() and (root**2-5)%p == 0
pts = nodes()
R = nmod_mpoly_ctx.get(('s','t'),p)
s,t = R.gens()
T = UP([0,1],p)


def reduceq(v):
    return int(v.p)*pow(int(v.q),-1,p)%p


def red(pair):
    return (reduceq(pair[0])+root*reduceq(pair[1]))%p


marks = [(red(x),red(y)) for x,y in pts]
assert len({a for a,b in marks}) == len({b for a,b in marks}) == 9


def equations(m,n,orders):
    return [row(pt,a,k-a,m,n) for pt,d in zip(pts,orders,strict=True)
            for k in range(d) for a in range(k+1)]


def expand(rows):
    out=[]
    for line in rows:
        out.extend([[v for a,b in line for v in (a,5*b)],
                    [v for a,b in line for v in (b,a)]])
    return Matrix(out)


def kernel(m,n,orders):
    # Compute and check a generator of a one-dimensional kernel over K.
    rows=equations(m,n,orders)
    rr,k=expand(rows).rref()
    dim=2*(1+m)*(1+n)
    assert k==dim-2
    piv=[next(j for j in range(dim) if rr[i,j]) for i in range(k)]
    j=next(i for i in range(dim) if i not in piv)
    cols=[Q(int(i==j)) for i in range(dim)]
    for i,h in enumerate(piv):
        cols[h]=-rr[i,j]
    out=list(zip(cols[::2],cols[1::2]))
    assert all(dot(x,out)==elt(0) for x in rows)
    assert any(red(c) for c in out)
    return {(i,j):out[i*(n+1)+j] for i in range(m+1) for j in range(n+1)}


def product(*polys):
    f={(0,0):elt(1)}
    for g in polys:
        out={}
        for (i,j),u in f.items():
            for (k,l),v in g.items():
                ij=i+k,j+l
                out[ij]=add(out.get(ij,elt(0)),mul(u,v))
        f=out
    return f


def bar(f):
    return R.from_dict({e:red(c) for e,c in f.items()})


def univar(f):
    assert not any(i for i,j in f.to_dict())
    C=UP([],p)
    for (i,j),a in f.to_dict().items():
        C[j]=int(a)
    return C


def coeff(f,i):
    return univar(R.from_dict({(0,j):int(c) for (k,j),c in f.to_dict().items() if k==i}))


def quadratic(f,x,y):
    c=f.compose(s+x,t+y).to_dict()
    assert all(not c.get(ij,0) for ij in [(0,0),(1,0),(0,1)])
    return tuple(int(c.get(ij,0)) for ij in [(2,0),(1,1),(0,2)])


def coordinates(f):
    return [quadratic(f,x,y)[1] for x,y in marks[:3]]


def net():
    rows=equations(4,5,[2]*9)+[row(pt,1,1,4,5) for pt in pts[:3]]
    M=nmod_mat([[red(d) for d in line] for line in rows],p)
    inv=M.inv()
    assert M.rank()==30
    W=[R.from_dict({(i//6,i%6):int(inv[i,j]) for i in range(30)}) for j in (27,28,29)]
    G=bar(kernel(4,4,[2]*9))
    assert G.degrees()==(4,4)
    # In mixed-coefficient coordinates the pencil is spanned by G and tG.
    a,b=coordinates(G),coordinates(t*G)
    line=[(a[k-2]*b[k-1]-a[k-1]*b[k-2])%p for k in range(3)]
    line=[c*pow(line[0],-1,p)%p for c in line]
    assert line==[1,583,9789]
    for f,c in ((G,a),(t*G,b)):
        assert f==sum(h*k for h,k in zip(W,c))
    return W,G,line


def hessians(W):
    # Dehomogenize the three mixed coefficients to (s,t,1) temporarily.
    D=[]
    for x,y in marks:
        a,b,c=[l[0]*s+l[1]*t+l[2] for l in zip(*[quadratic(f,x,y) for f in W])]
        d=b*b-4*a*c
        assert d.total_degree()==2
        D.append(d)
    assert all(u.gcd(v).is_constant() for u,v in combinations(D,2))
    return D


def ordinary(f):
    for a,b in marks:
        A,B,C=quadratic(f,a,b)
        assert (B*B-4*A*C)%p


def witness_test(W):
    P=2*W[0]+3*W[1]+W[2]
    ordinary(P)
    D=univar(P.discriminant('s'))
    assert D.degree()==30
    for a,b in marks:
        D,rem=divmod(D,(T-b)**2)
        assert not rem
    assert D.degree()==12 and D.gcd(D.derivative()).degree()==0
    assert all(D(y) for x,y in marks)
    assert (2+3*583+9789)%p
    print('Witness projection: degrees 30 and 12, squarefree residual, disjoint from nine marks.')


def main():
    W,G,line=net()
    print('Prime',p,'image of sqrt(5)',root,'mixed system rank 30.')
    print('First and second coordinates separately distinct. Mixed line:',*line)
    D=hessians(W)
    print('Nine degree-two Hessian tests, 36 pairwise gcds constant.')
    ordinary(G)
    assert G.subs({'t':1}).degrees()[0]==4 and G.discriminant('s').subs({'t':1})
    assert all(b!=1 for a,b in marks)
    print('The (4,4) kernel has dimension one. The fiber t=1 cuts it in four simple points.')
    witness_test(W)


if __name__=='__main__':
    main()
