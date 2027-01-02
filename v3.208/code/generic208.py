"""Small explicit augmented minors for the limiting proof of Theorem 3."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from math import factorial as fac, gcd, comb
from itertools import combinations_with_replacement
from functools import cache
from flint import fmpz_mat, fmpz_poly as Poly, fmpz_mpoly_ctx

X=Poly([0,1])

@cache
def exp(w,p):
    if p==0:
        return [()] if w==0 else []
    return [b+(i,) for i in range(w//p+1) for b in exp(w-i*p,p-1)]

def pivots(mat):
    rr,den,r=mat.rref()
    assert den
    return [next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(r)]

def check(p,H):
    ctx=fmpz_mpoly_ctx.get(tuple("b"+str(i) for i in range(p))+("a",))
    a=ctx.gens()[-1]
    n=H-1
    cap=p*n
    def mono(b):
        return ctx.from_dict({b+(0,):1})
    def weight(b):
        return sum(j*k for j,k in enumerate(b[:p],1))
    def trim(f):
        return ctx.from_dict({b:t for b,t in f.to_dict().items() if weight(b)<=cap})
    columns=[b for w in range(cap+1) for b in exp(w,p)]
    idx={b:i for i,b in enumerate(columns)}
    def vector(f):
        row=[Poly([]) for _ in columns]
        for b,t in f.to_dict().items():
            if weight(b)<=cap:
                row[idx[b[:-1]]][b[-1]]=t
        return row
    # F[j] is j! times the coefficient before division by a.
    F=[ctx.constant(1)]
    for j in range(1,H+p):
        term=0
        for b in exp(j,p):
            c=fac(j)
            for i in b:
                c//=fac(i)
            f=c*mono(b)
            for i in range(sum(b)):
                f*=a-i
            term+=f
        F.append(term)
    rel=[]
    for j in range(H,H+p):
        q=F[j]//a
        assert q*a==F[j]
        for w in range(cap-j+1):
            for b in exp(w,p):
                rel.append(vector(mono(b)*q))
    R=[F[0]]+[F[j]-j*F[j-1] for j in range(1,H+1)]
    C={j:sum(comb(H-i,j-i)*(fac(j)//fac(i))*H**i*(-R[1])**(j-i)*R[i]
             for i in range(j+1)) for j in range(2,H+1)}
    c={j:C[j].to_dict().get((0,)*(p+1),0) for j in C}
    assert c[2] and c[3]
    B={3:c[2]**3*C[3]**2-c[3]**2*C[2]**3}
    for j in range(4,H+1):
        u=j%2
        l=(j-3*u)//2
        B[j]=c[2]**l*c[3]**u*C[j]-c[j]*C[2]**l*C[3]**u
    for j in B:
        q=B[j]//a
        assert q*a==B[j]
        B[j]=trim(q)
    zero=fmpz_mat([[z[0] for z in row] for row in rel])
    sel=pivots(zero.transpose())
    rho=len(columns)-comb(n+p,p)
    assert len(sel)==rho
    beta=comb(n+p-1,p)
    for k in (p*max(6,H)+2,p*max(6,H)+3):
        rows=[rel[i] for i in sel]
        for parts in combinations_with_replacement([0]+list(range(3,H+1)),p):
            acc=F[0]
            w=k
            for j in parts:
                if j:
                    acc=trim(acc*B[j])
                    w-=6 if j==3 else j
            assert w>=2
            if w%2:
                acc=trim(acc*C[3])
                w-=3
            for _ in range(w//2):
                acc=trim(acc*C[2])
            rows.append(vector(acc))
        assert len(rows)==rho+beta
        col=pivots(fmpz_mat([[z[0] for z in row] for row in rows]))
        assert len(col)==rho+beta
        A=[[row[i] for i in col] for row in rows]
        d=sum(max(z.degree() for z in r) for r in A)
        assert d<=rho*(n+p-1)+beta*k
        def det(t):
            return fmpz_mat([[z(t) for z in r] for r in A]).det()
        y=[det(i) for i in range(d+1)]
        V=Poly([])
        prod=Poly([1])
        for i in range(d+1):
            z,r=divmod(y[0],fac(i))
            assert not r
            V+=prod*z
            prod*=X-i
            y=[v-u for u,v in zip(y,y[1:])]
        assert V[0] and V(-1)==det(-1)
        V=V//V.content()
        if V[0]<0: V=-V
        Q=Poly([v*H**i for i,v in enumerate(V)][::-1])
        possible=sorted(int(t) for t,m in Q.roots() if t>2*p and gcd(t,H)==1
                        and (t-p-1)*H-2*t>max(H,t))
        def csv(seq):return ','.join(map(str,seq))
        print(p,H,k,rho,beta,V.degree(),possible,csv(sel),csv(col),csv(V),flush=True)

if __name__=="__main__":
    print("p H k rho beta degree possible relation_ids columns primitive_coefficients_ascending")
    for p,H in [(2,4),(2,5),(3,4),(3,5)]:
        check(p,H)
