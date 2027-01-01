"""Independent symbolic lower bounds for (30) using centered coefficients.
Run with Python 3.12 and python-flint 0.9.0. All mathematical inputs are generated locally.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from math import factorial as fac, comb
from functools import cache
from itertools import product
if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
from flint import fmpz_poly as Poly, fmpz_mpoly_ctx, fmpz_mat, nmod_mat

X=Poly([0,1])
ONE=Poly([1])
ZERO=Poly([])

def primitive(row):
    g=ZERO
    for z in row:
        g=g.gcd(z)
        if g==1:
            return row
    if not g:
        return row
    ans=[z//g for z in row]
    assert all(v*g==u for v,u in zip(ans,row))
    return ans

def dual(rows,n):
    # Search for polynomial vectors perpendicular to all relation rows.
    # Only the final orthogonality is used. No division on specialized matrices.
    pivots={}
    for row in rows:
        r=row
        for i,s in pivots.items():
            if r[i]:
                r=primitive([s[i]*b-r[i]*a for a,b in zip(s,r)])
        if any(r):
            i=min((j for j in range(n) if r[j]),key=lambda j:r[j].degree())
            pivots[i]=primitive(r)
    for j in range(n):
        if j not in pivots:
            v=[ZERO]*n
            v[j]=ONE
            for i,row in reversed(list(pivots.items())):
                tot=sum((a*b for a,b in zip(row,v)),ZERO)
                if tot:
                    v=[row[i]*t for t in v]
                    v[i]=-tot
                    v=primitive(v)
            assert all(not sum((a*b for a,b in zip(row,v)),ZERO) for row in rows)
            yield v

def weight(u):
    return u[0]+2*u[1]+3*u[2]

@cache
def mon(w):
    return [(w-3*k-2*j,j,k) for k in range(w//3+1)
            for j in range((w-3*k)//2+1)]

def projections(H):
    # j! [z^j] (1 + e1 z + e2 z^2 + e3 z^3)^t by the multinomial theorem.
    ring=fmpz_mpoly_ctx.get(('s','b','c','t'))
    s,b,c,t=ring.gens()
    one=ring.constant(1)
    F=[]
    for w in range(H+3):
        row=ring.constant(0)
        for i,j,k in mon(w):
            term=fac(w)//(fac(i)*fac(j)*fac(k))*s**i*b**j*c**k
            for a in range(i+j+k):
                term*=t-a
            row+=term
        F.append(row)
    def grouped(poly):
        out={}
        for (i,j,k,d),a in poly.to_dict().items():
            key=(i,j,k)
            out.setdefault(key,Poly([]))[d]=a
        return out
    top=3*(H-1)
    columns=[]
    for w in range(top+1):
        basis=mon(w)
        rel=[]
        for d in range(H,H+3):
            for i,j,k in mon(w-d):
                g=grouped(F[d]*s**i*b**j*c**k)
                assert all(weight(e)==w for e in g)
                rel.append([g.get(e,ZERO) for e in basis])
        for v in dual(rel,len(basis)):
            columns.append([(e,u) for e,u in zip(basis,v) if u])
    assert len(columns)==comb(H+2,3)
    # j! R_j after evaluating the exceptional variable at 1.
    R=[one]+[F[j]-j*F[j-1] for j in range(1,H+1)]
    # H^j j! times the translated elementary coefficient at j, for 2 <= j <= H.
    centered={j:sum(comb(H-i,j-i)*(fac(j)//fac(i))*H**i*(-R[1])**(j-i)*R[i]
                    for i in range(j+1)) for j in range(2,H+1)}
    @cache
    def val(parts):
        if not parts:
            return one
        r=centered[parts[-1]]*val(parts[:-1])
        return ring.from_dict({u:a for u,a in r.to_dict().items() if weight(u)<=top})
    def projected(k):
        for p in product(*(range(k//j+1) for j in range(2,H+1))):
            if sum(j*a for j,a in enumerate(p,2))==k:
                parts=tuple(j for j,a in enumerate(p,2) for _ in range(a))
                r=grouped(val(parts))
                yield [sum((u*r.get(e,ZERO) for e,u in v),ZERO) for v in columns]
    return projected

def select(rows):
    # This specialization serves only to find row and column indices.
    prime=1000000007
    def piv(mat):
        rr,r=mat.rref()
        return [next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(r)]
    T=nmod_mat([[int(a(-7))%prime for a in row] for row in rows],prime)
    ri=piv(T.transpose())
    ci=piv(T)
    return [[rows[i][j] for j in ci] for i in ri], ri, ci

def determinant(A):
    # Sum of maximum degrees per column bounds the degree by Leibniz.
    d=sum(max(z.degree() for z in col) for col in zip(*A))
    def value(t):
        return fmpz_mat([[a(t) for a in row] for row in A]).det()
    data=[value(t) for t in range(d+1)]
    V=ZERO
    base=ONE
    for i in range(d+1):
        z,r=divmod(data[0],fac(i))
        assert not r
        V+=base*z
        data=[b-a for a,b in zip(data,data[1:])]
        base*=X-i
    assert V and V(-7)==value(-7)
    return V,d

@cache
def rect(h,r):
    # Partitions inside an h by r rectangle, counted via row lengths.
    from itertools import combinations_with_replacement
    counts=[0]*(h*r+1)
    for lengths in combinations_with_replacement(range(h+1),r):
        counts[sum(lengths)]+=1
    return Poly(counts)

def goals(H):
    # (23), (25), (30). In the required weights an endpoint has constant 1.
    J=max(3*H+4,21)
    def B(r):
        return rect(H,r)+sum(X**l for l in range(r+1,J+1))*rect(H-1,r)
    D=(X**8+X**10)*(rect(H-2,2)+X**4*rect(H-2,1)+X**8)
    target=B(3)-X*(B(2)+X**6*rect(H-2,3)+D)
    return [int(target[k]) for k in range(J+1)]

def check(H):
    proj=projections(H)
    for k,r in enumerate(goals(H)):
        if r==0:
            assert k==1
            print(H,k,r,'- - - vacuous - - -',flush=True)
            continue
        rows=list(proj(k))
        A,ri,ci=select(rows)
        assert len(A)==r
        V,d=determinant(A)
        R=Poly([a*H**i for i,a in enumerate(V)][::-1])
        # At M=4H+4+s the reversed determinant has constant sign for s>=0.
        S=ZERO
        for a in reversed(R.coeffs()):
            S=S*(X+4*H+4)+a
        assert S.degree()==R.degree() and S[0]
        assert all(a>0 for a in S) or all(a<0 for a in S)
        # Retain the chosen indices and every shifted determinant coefficient.
        # Rows and columns are zero-based. Coefficients are in ascending order.
        def csv(seq):
            return ','.join(str(a) for a in seq)
        print(H,k,r,d,V.degree(),S.degree(),'one-sign',csv(ri),csv(ci),csv(S),flush=True)

if __name__=='__main__':
    print('H k minor_order degree_bound determinant_degree shifted_degree test rows columns coefficients')
    for h in (4,5,6):
        check(h)
