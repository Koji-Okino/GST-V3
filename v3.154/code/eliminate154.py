"""Characteristic-zero elimination for B,C,D. No numerical root selection."""
import limit
import sympy as s
from functools import reduce
from itertools import product
from flint import fmpz_mpoly_ctx
from pencils154 import a,b,t,x,y,z,w,quad,DATA
import json

ctx=fmpz_mpoly_ctx.get(('x','y','z','a','b','w'))
X,Y,Z,A,B,W=ctx.gens()
def integer(p):
    h=s.Poly(p,x,y,z,a,b,w,domain=s.QQ).clear_denoms(convert=True)[1]
    return ctx.from_dict({i:int(k) for i,k in h.terms()})

def equations(case):
    i,r,l,n=quad(case)
    f,g,h=[p.subs(t,k) for p,k in zip((i,r,l),(x,y,z))]
    ix,ry,lz=[p.coeff(t)+k for p,k in zip((i,r,l),(x,y,z))]
    if case=='B':
        f=x
        K=(t-w)*(t-y)*(t-z)
        T=i*(t+ry)
    else:
        K=(t-x)*(t-y)*(t-z)
        T=(t+ix)*(t+ry)*((t+w) if case=='C' else w)
    p,q=s.Poly(T-2*K,t).rem(s.Poly(n,t)).all_coeffs()
    d=s.rem((T-K).subs(t,-lz),h,z)
    assert all(s.degree(j,w)==1 for j in (p,q,d))
    return [integer(o) for o in (f,g,h,p,q,d)]

def norms(case):
    f,g,h,p,q,d=equations(case)
    u,v,r=[i.resultant(j,5) for i,j in ((p,q),(q,d),(p,d))]
    gen=[]
    for H in (u,v,r,u+v+r,u+2*v-r):
        for j,k in ((h,2),(g,1),(f,0)):
            H=H.resultant(j,k)
        assert H
        while not H%(A+2*B):
            H=H//(A+2*B)
        gen.append(H//H.content())
    print(case,"bidegrees of norms after division:",[tuple(map(int,G.degrees()[3:5])) for G in gen])
    return gen

def gcd(seq):
    return reduce(lambda h,g:h.gcd(g),seq)

def polynomial(case):
    return {'B':243*a**3-918*a**2-3948*a+856,
        'C':14348907*a**7+441096030*a**6+3262732812*a**5+10208840184*a**4+
           14907778704*a**3+8796459168*a**2-397116864*a-1978145152,
        'D':287424288*a**6-1347162840*a**5+2621206899*a**4-2700251532*a**3+
           1544591349*a**2-462209586*a+56372522}[case]

def recover_b(case):
    gen=norms(case)
    rs=[gen[0].resultant(g,4) for g in gen[1:]]
    assert all(rs)
    common=gcd(rs)
    print(case,"resultant degrees",[int(i.degrees()[3]) for i in rs],"gcd",int(common.degrees()[3]))
    m=polynomial(case)
    bad={'B':(a+2)*(3*a+4)**4*(3*a-2)**6,
         'C':(3*a+2)**2*(9*a**2+24*a+4)**3*(a+2)**4*(3*a-2)**12*(3*a+4)**36,
         'D':(9*a**2-6*a-2)**2*(3*a-2)**4*(a-1)**16*(3*a-4)**40}[case]
    assert common//common.content()==integer(m**(2 if case=='D' else 1)*bad)
    assert s.Poly(m,a).is_irreducible
    i,r,l,n=quad(case)
    obstruction=integer((a+2*b)*s.resultant(i,r,t)*s.resultant(r,n,t))
    answer=None
    for fac in sorted((p for p,k in common.factor()[1]),key=str):
        e=sum(a**int(j[3])*int(v) for j,v in fac.terms())
        if s.degree(e,a)==1:
            K=s.QQ
            av=K.convert(s.solve(e,a)[0])
        else:
            K=s.QQ.algebraic_field(s.CRootOf(e,0))
            av=K.unit
        _,tb=s.ring('b',K)
        def spec(g):
            return sum(tb**int(j[4])*av**int(j[3])*int(v) for j,v in g.terms())
        D=gcd(map(spec,gen)).monic()
        if s.expand(e-m)==0:
            assert D.degree()==1
            bv=-D[(0,)]
            assert spec(obstruction).evaluate(0,bv)
            answer=K,av,bv
            print(case,"irreducible degree",s.degree(e,a),"gcd in b is linear.")
        else:
            assert D and not spec(obstruction)**5 % D
            print(case,"excluded",e,"gcd degree",D.degree(),"by the fifth power test.")
    assert answer
    return answer

def solve(case):
    K,av,bv=recover_b(case)
    f,g,h,p,q,d=equations(case)
    dims=(1 if case=='B' else 2,2,2)
    basis=list(product(*(range(k) for k in dims)))
    multipliers=[X**i*Y**j*Z**k for i,j,k in basis]
    u,v,r=[i.resultant(j,5) for i,j in ((p,q),(q,d),(p,d))]
    def row(o):
        # Reduction by the three monic equations (cleared denominators).
        for j,axis in ((h,2),(g,1),(f,0)):
            D=j.degrees()[axis]
            lead=next(int(v) for e,v in j.terms() if e[axis]==D)
            while o and o.degrees()[axis]>=D:
                top=ctx.from_dict({tuple(int(e[l]-(D if l==axis else 0)) for l in range(6)):v
                                   for e,v in o.terms() if e[axis]==o.degrees()[axis]})
                o=o*lead-top*j
                if o:o=o//o.content()
        out=[K.zero]*len(basis)
        for e,v in o.terms():
            idx=basis.index(tuple(map(int,e[:3])))
            out[idx]+=av**int(e[3])*bv**int(e[4])*int(v)
        return out
    matrix=[row(m*j) for m in multipliers for j in (u,v,r)]
    # First coordinate of evaluation is one. Pivot in all other columns.
    n=len(basis)
    for i in range(1,n):
        j=next(k for k in range(i-1,len(matrix)) if matrix[k][i])
        matrix[i-1],matrix[j]=matrix[j],matrix[i-1]
        c=matrix[i-1][i]
        pivot=matrix[i-1]=[d/c for d in matrix[i-1]]
        for k,V in enumerate(matrix):
            if k!=i-1 and V[i]:
                matrix[k]=[r-V[i]*s for r,s in zip(V,pivot)]
    assert not any(any(row) for row in matrix[n-1:])
    co=[K.one]+[-row[0] for row in matrix[:n-1]]
    xv=K.zero if case=='B' else co[4]
    yv,zv=co[2],co[1]
    assert co==[xv**i*yv**j*zv**k for i,j,k in basis]
    def evalat(o,wv=K.zero):
        vals=xv,yv,zv,av,bv,wv
        return sum((reduce(lambda h,j:h*vals[j]**int(e[j]),range(6),K.convert(v)) for e,v in o.terms()),K.zero)
    D=next(j for j in (p,q,d) if evalat(j.derivative(5)))
    wv=-evalat(D)/evalat(D.derivative(5))
    assert not any(evalat(o,wv) for o in (f,g,h,p,q,d))
    print(case,"matrix",3*n,"by",n,"rank",n-1,"all six equations verified.")
    return {name:[str(i) for i in val.to_list()] for name,val in zip('bxyzw',(bv,xv,yv,zv,wv))}

if __name__=='__main__':
    out={case:solve(case) for case in 'BCD'}
    assert out==json.loads((DATA/'parameters154.json').read_text('ascii'))
    print("All reduced parameter vectors agree.")
