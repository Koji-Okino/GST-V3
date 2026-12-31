"""Exact residual coefficients on V6, V7, V8 and univariate sections."""
import limit
from sympy import Matrix, Poly, QQ, cancel, factor, symbols, resultant, subresultants, degree
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from boundary113 import A,B,U,V,F,X,Y,N,variables,chart1,graph,vanishes
from plane115 import cubics

def compute(k):
    # Coordinates of differentiation are unchanged even when using another
    # parameter system on the center to simplify rational functions.
    ctr=graph(k-1)
    cols=[v for v in variables if v in ctr]
    if k==6:
        parameters=(U,V,X)
    elif k==7:
        parameters=(U,B,X)
        ctr.pop(B)
        ctr[Y]=(X+U)*(B-U)/(2*U**2)
    else:
        parameters=(V,A,Y)
        ctr.pop(A)
        ctr[X]=Y*(A-V)/(2*V**2)-1
    assert set(parameters)==set(variables)-set(ctr)
    K=QQ.frac_field(*parameters)
    rows=chart1+cubics()
    assert vanishes([g.xreplace(ctr) for g in rows])
    jac=Matrix(rows).jacobian(cols).xreplace(ctr).applyfunc(cancel)
    mat=DomainMatrix.from_Matrix(jac).convert_to(K)
    skip=7 if k==6 else (9 if k==7 else 8)
    free=cols.index(F)
    rr=[j for j in range(10) if j!=skip]
    cc=[j for j in range(10) if j!=free]
    minor=mat.extract(rr,cc)
    det=minor.det()
    assert det
    inv=minor.inv()
    def lift(v,e):
        u=[e]*10
        for j,w in zip(cc,v.to_list()):u[j]=w[0]
        return DomainMatrix([[h] for h in u],(10,1),K)
    q=lift(-inv*mat.extract(rr,[free]),K.one)
    assert (mat*q).is_zero_matrix
    # Use a single denominator in the jet substitution.
    s=symbols("s")
    R,*gens=ring((*parameters,s),QQ)
    ss=gens[-1]
    polys=[Poly(g,*variables,N,domain=QQ) for g in rows]
    def jet(m,order,v):
        arc={h:[K.from_sympy(ctr.get(h,h)),K.zero,K.zero] for h in variables+[N]}
        for h,a,b in zip(cols,q.to_list(),v.to_list()):arc[h][1:]=[a[0],b[0]]
        den=K.one.denom
        for values in arc.values():
            for val in values:den=den.lcm(val.denom)
        def liftcoef(a):
            return R.from_dict({(*e,0):c for e,c in (a.numer*den.exquo(a.denom)).items()})
        entries=[sum(liftcoef(a)*ss**j for j,a in enumerate(values)) for values in arc.values()]
        def single(poly):
            assert poly.is_homogeneous
            out=R.zero
            for powers,c in poly.terms():
                term=R(c)
                for a,d in zip(entries,powers):
                    if d:term*=a**d
                out+=term
            num=den.ring.from_dict({e[:-1]:c for e,c in out.items() if e[-1]==order})
            return K.field.new(num,den**poly.total_degree())
        return DomainMatrix([[single(poly)] for poly in polys[:m]],(m,1),K)
    b=jet(19,2,q*0)
    v=lift(-inv*b.extract(rr,[0]),K.zero)
    obs=b+mat*v
    assert obs.extract(rr,[0]).is_zero_matrix
    beta=[f[0] for f in obs.to_list()[10:]]
    alpha=obs.to_list()[skip][0]
    if k==6:
        assert not alpha
        c=jet(10,3,v)
        alpha=(c.extract([skip],[0])-mat.extract([skip],cc)*inv*c.extract(rr,[0])).to_list()[0][0]
    assert alpha
    return factor(det.as_expr()),factor(alpha.as_expr()),[factor(m.as_expr()) for m in beta]


def primitive(f):
    p=f.clear_denoms(convert=True)[1].primitive()[1]
    return -p if p.LC()<0 else p

def first(det,alpha,beta):
    # Two hyperplanes giving the new degree-four section of V6.
    t=symbols("t")
    i,l=1+2*t,5+7*t
    X1=i*(15+22*t+3*l)/(i-3*l)
    Y1=-l*(X1+i)/i
    assert cancel(X1+3*Y1-(15+22*t))==0
    sub={U:i,V:l,X:X1}
    def P(z):return Poly(z,t,domain=QQ)
    num,den=map(P,cancel(alpha.xreplace(sub)).as_numer_denom())
    H=num.sqf_part()
    for p in (num.diff(),den):
        H=H.exquo(H.gcd(p))
    for h in (i,l,i-1,l-1,i-l,i-3*l,X1,Y1,X1+i,
              det.xreplace(sub),beta[0].xreplace(sub)):
        for v in cancel(h).as_numer_denom():
            H=H.exquo(H.gcd(P(v)))
    H=primitive(H)
    assert H.all_coeffs()==[81830,197021,175285,68088,9700]
    print("V6 first cubic:",H.all_coeffs(),flush=True)
    return H.degree()

def second(k,det,alpha,bs):
    # Auxiliary hyperplanes: X=T, X+3Y=T, Y+3X=T in this order.
    x,y,Z={6:(U,V,X),7:(U,B,X),8:(V,A,Y)}[k]
    T=5+7*x+11*y
    D=2*x*x+3*(y-x)
    if k==6:
        X1,Y1=T,-(T+x)*y/x
        i,l=x,y
    elif k==7:
        X1=(2*x*x*T-3*x*(y-x))/D
        Y1=(X1+x)*(y-x)/(2*x*x)
        i,l=x,1
    else:
        Y1=(T+3)*2*x*x/D
        X1=Y1*(y-x)/(2*x*x)-1
        i,l=1,x
    assert cancel({6:X1,7:X1+3*Y1,8:Y1+3*X1}[k]-T)==0
    z=X1 if k<8 else Y1
    def tr(f):return cancel(f.subs(Z,z))
    def P(f):return Poly(f,x,y,domain=QQ)
    def Q(f):return Poly(f,x,domain=QQ)
    b=0
    for h,w in zip(bs,[2,3,5,7,11,13,17,19,23],strict=True):
        b=cancel(b+w*h)
    na,da=tr(alpha).as_numer_denom()
    nb,db=tr(b).as_numer_denom()
    a,b=P(na),P(nb)
    # Strip only factors which are units on the chosen open set.
    units=[i,l,i-l,X1,Y1,X1+i,x-1,tr(det)]
    units.extend([l-1] if k==6 else [i*Y1+(X1+i)*l,D])
    def strip(p,q):
        while True:
            g=p.gcd(q)
            if g.total_degree()==0:return p
            p=p.exquo(g)
    for d in units:
        for v in cancel(d).as_numer_denom():
            a,b=strip(a,P(v)),strip(b,P(v))
    ds=(a.total_degree(),b.total_degree(),a.degree(y),b.degree(y))
    assert ds==((3,1,3,1) if k==6 else (9,11,7,9))
    f,g=a.as_expr(),b.as_expr()
    C1,C0=subresultants(f,g,y)[-2:]
    assert degree(C1,y)==1
    R=Q(resultant(f,g,y))
    assert R==Q(C0) and R.degree()==(3 if k==6 else 95)
    H=R.sqf_part()
    def drop(v):
        nonlocal H
        H=H.exquo(H.gcd(Q(v)))
    drop(R.diff().as_expr())
    for h in (f,g,C1):drop(Poly(h,y).LC())
    for d in units+[tr(bs[0]),da,db]:
        for h in cancel(d).as_numer_denom():
            drop(resultant(f,h,y))
    H=primitive(H)
    assert H.degree()==(3 if k==6 else 37)
    assert R.rem(H).is_zero and H.gcd(R.diff()).is_one
    print("V"+str(k),"degrees",ds,"resultant",R.degree(),"retained",H.degree())
    print("Descending coefficients:",*H.all_coeffs(),flush=True)
    return H.degree()

def main():
    degrees=[]
    for k in (6,7,8):
        d,a,b=compute(k)
        if k==6:
            assert b==[8*V,-8*U,-8*V,8*V,0,8*U,0,0,0]
            new=first(d,a,b)
        degrees.append(second(k,d,a,b))
    b2=5206-2*(new-3)
    B=3*b2-2*sum(degrees)
    print("Second cubic weight:",2*sum(degrees))
    print("b2, B, 3B, quotient:",b2,B,3*B,3*B//2)
    assert [b2,B,3*B,3*B//2]==[5204,15458,46374,23187]

if __name__=="__main__":
    main()
