"""Symbolic lower bounds from centered coefficients for two weights per pair.
Run with Python 3.12 and python-flint 0.9.0. All mathematical inputs are generated locally.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))

verify_unreduced = run_path(str(Path(__file__).with_name("direct208.py")))["verify"]
from math import factorial as fac, comb, gcd
from hashlib import sha256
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
    return sum(j*a for j,a in enumerate(u[:P],1))

@cache
def terms(w,d):
    if d==1:
        return [(w,)] if w>=0 else []
    return [u+(i,) for i in range(w//d+1) for u in terms(w-d*i,d-1)]

def mon(w):
    return terms(w,P)

def projections(H):
    ring=fmpz_mpoly_ctx.get(tuple('e'+str(j+1) for j in range(P))+('t',))
    *variables,t=ring.gens()
    one=ring.constant(1)
    def mono(exps):
        return ring.from_dict({exps+(0,):1})
    F=[]
    for w in range(H+P):
        row=ring.constant(0)
        for exps in mon(w):
            term=mono(exps)
            f=fac(w)
            for d in exps:
                f//=fac(d)
            for a in range(sum(exps)):
                term*=t-a
            row+=f*term
        F.append(row)
    def grouped(poly):
        out={}
        for u,a in poly.to_dict().items():
            key,d=u[:-1],u[-1]
            out.setdefault(key,Poly([]))[d]=a
        return out
    top=P*(H-1)
    columns=[]
    for w in range(top+1):
        basis=mon(w)
        rel=[]
        for d in range(H,H+P):
            for exps in mon(w-d):
                g=grouped(F[d]*mono(exps))
                assert all(weight(e)==w for e in g)
                rel.append([g.get(e,ZERO) for e in basis])
        for v in dual(rel,len(basis)):
            columns.append([(e,u) for e,u in zip(basis,v) if u])
    assert len(columns)==comb(H+P-1,P)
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
            if sum(j*a for j,a in enumerate(p,2))==k and p[1]//2+sum(p[2:])<=P:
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

def determinant(A,H):
    # Degree bound by columns. Remove their polynomial gcds and integer row contents.
    N=len(A)
    d=sum(max(z.degree() for z in col) for col in zip(*A))
    cols=[]
    reduction=ONE
    for col in zip(*A):
        g=ZERO
        for p in col:
            g=g.gcd(p)
        h=[p//g for p in col]
        assert all(a*g==b for a,b in zip(h,col))
        cols.append(h)
        reduction*=g
    B=list(map(list,zip(*cols)))
    for i,row in enumerate(B):
        g=0
        for p in row:
            g=gcd(g,int(p.content()))
        if g>1:
            B[i]=[a//g for a in row]
            assert all(a*g==b for a,b in zip(B[i],row))
            reduction*=g
    # Smith form over Q[X] bounds the vanishing order at 0 below by
    # the nullity on (Q[X]/(X^3))^N. At other roots use ordinary nullity.
    T=fmpz_mat([[p[h-l] if h>=l else 0 for l in range(3) for p in row]
                for h in range(3) for row in B])
    num=X**(3*N-T.rank())
    D=max(p.degree() for row in B for p in row)
    # Equations (44)-(45). Retain the individual nonzero nullities.
    cap = 2*P
    points = []
    zero_order = num.degree()
    short = num
    for b in range(1,cap+1):
        for a in range(1,H+1):
            if gcd(a,b)>1:
                continue
            powers=[b**(D-i)*a**i for i in range(D+1)]
            def scaled(p):
                return sum(c*t for c,t in zip(p,powers))
            mat=fmpz_mat([[scaled(p) for p in row] for row in B])
            order = N-mat.rank()
            if order:
                points.append((a,b,order))
                num *= (X*b-a)**order
        if b == 6:
            short = num
    assert cap >= 6 and num.degree()==zero_order+sum(t for _,_,t in points)
    assert num.degree()-short.degree()==sum(t for _,b,t in points if b>6)

    # Both denominator bounds share the integer evaluations of B.
    @cache
    def raw(t):
        return fmpz_mat([[a(t) for a in row] for row in B]).det()

    def restore(factors):
        m = d-reduction.degree()-factors.degree()
        assert m >= 0
        # Gauss's lemma gives an integral quotient. Recover it by forward
        # differences at -1,-2,...,-(m+1), then test at another point.
        def value(t):
            q,r=divmod(raw(t),factors(t))
            assert not r
            return q
        data=[value(-t) for t in range(1,m+2)]
        V=ZERO
        base=ONE
        for i in range(m+1):
            z,r=divmod(data[0],fac(i))
            assert not r
            V+=base*z
            data=[b-a for a,b in zip(data,data[1:])]
            base*=(-X-i-1)
        assert V and V(11)==value(11)
        V*=reduction*factors
        assert V.degree()<=d
        assert V(-7)==fmpz_mat([[z(-7) for z in row] for row in A]).det()
        return V,m

    V,m = restore(num)
    m6=m
    if cap>6:
        alternate,m6 = restore(short)
        assert alternate==V and m6-m==num.degree()-short.degree()
    field_digest = verify_unreduced(A,V,d)
    detail = ','.join(f'{a}/{b}={t}' for a,b,t in points) or '-'
    audit=(cap,zero_order,detail,m6,m6-m,d+1,V.degree()+1,field_digest)
    return V,d,reduction.degree(),num.degree(),m,audit

def check(H):
    proj=projections(H)
    for k in [max(6,H)*P+2,max(6,H)*P+3]:
        r=comb(H+P-2,P)
        rows=list(proj(k))
        A,ri,ci=select(rows)
        assert len(A)==r==len(rows),(H,k,len(A),r,len(rows))
        V,d,c,n,m,audit=determinant(A,H)
        R=Poly([a*H**i for i,a in enumerate(V)][::-1])
        # M >= B is covered by the sign of every coefficient of R(X+B).
        B=3*H+5 if P==3 else 2*P+1
        for _ in range(12):
            S=R(X+B)
            if all(a>0 for a in S) or all(a<0 for a in S):
                break
            B*=2
        else:
            raise ArithmeticError("No sign certificate found")
        assert S.degree()==R.degree() and S[0]
        small=[M for M in range(2*P+1,B) if gcd(M,H)==1 and (M-P-1)*H-2*M>max(M,H)]
        assert all(R(M) for M in small)
        # A reproducible digest of all shifted coefficients, signed decimal
        # integers in ascending order, separated by commas, no final newline.
        def csv(seq):
            return ','.join(str(a) for a in seq)
        digest=sha256(csv(S).encode('ascii')).hexdigest()
        print(P,H,k,r,d,c,n,m,V.degree(),S.degree(),B,len(small),
              '+' if S[0]>0 else '-',csv(ri),csv(ci),digest,*audit,flush=True)

def verify(pairs):
    global P
    print('p H k order bound content factors residual degree reversed shift small sign rows columns sha256 cap nu nonzero m6 delta evaluations coefficients mod_sha256')
    for P,H in pairs:
        check(H)
