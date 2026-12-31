"""Residual surfaces after removing the threefolds V4--V8 of v3.113.

Run with the inherited boundary113, plane115, degree112 and limit modules
on the import path. The generic tests use all nine cubics. The two-plane
section tests use one witness cubic at a time. All arithmetic is exact.
"""
import limit
from sympy import Matrix, symbols, cancel, Poly, QQ
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from boundary113 import (F, U, V, X, Y, variables, chart1, graph,
                         exact, vanishes)
from plane115 import cubics
x,s=symbols('x s')
K=QQ.frac_field(x)
S,xx,ss=ring((x,s),QQ)

def coeff(rows,center,cols,q,v,order):
    # Clear the same denominator in every coordinate. All rows homogeneous.
    arc={k:[K.from_sympy(val),K.zero,K.zero] for k,val in center.items()}
    for k,a,b in zip(cols,q,v):
        arc[k][1:]=[a,b]
    den=K.one.denom
    for vals in arc.values():
        for val in vals:
            den=den.lcm(val.denom)
    def lift(a):
        return S.from_expr((a.numer*den.exquo(a.denom)).as_expr())
    data=[sum(lift(a)*ss**i for i,a in enumerate(vals)) for vals in arc.values()]
    def jet(g):
        pol=Poly(g,*arc.keys(),domain=QQ)
        assert pol.is_homogeneous
        val=S.zero
        for powers,c in pol.terms():
            term=S(c)
            for a,m in zip(data,powers):
                if m:term*=a**m
            val+=term
        res=sum(c*x**i for (i,j),c in val.items() if j==order)
        return K.from_sympy(res/den.as_expr()**pol.total_degree())
    return DomainMatrix([[jet(g)] for g in rows],(len(rows),1),K)

def section(k,rest):
    # For V7 and V8 put Y+3b or X+3a on the line instead of Y or X.
    sub=dict(zip(rest,(1+2*x,5+7*x,15+22*x)))
    extra=1+0*x
    if k==7:
        extra=sub[X]+sub[U]+6*sub[U]**2
        sub[Y]=cancel((sub[Y]-3*sub[U])*(sub[X]+sub[U])/extra)
    if k==8:
        extra=sub[Y]+6*sub[V]**2
        sub[X]=cancel(((sub[X]-3*sub[V])*sub[Y]-6*sub[V]**2)/extra)
    return sub,extra


def check(k,nine):
    ctr=graph(k-1)
    cols=[v for v in variables if v in ctr]
    rest=[v for v in variables if v not in ctr]
    assert len(cols)==10
    assert rest==[[U,X,Y],[V,X,Y],[U,V,X],[U,X,Y],[V,X,Y]][k-4]
    assert vanishes([g.xreplace(ctr) for g in chart1+nine])
    jac=Matrix(chart1+nine).jacobian(cols).xreplace(ctr)
    assert exact(jac).rank()==9
    # Only now specialize to the two hyperplanes.
    sub,extra=section(k,rest)
    center={a:cancel(g.xreplace(sub)) for a,g in ctr.items()}|sub
    witness=int(k==4)   # U2(1) on V4, U1(0) elsewhere
    jac=jac.extract(list(range(10))+[10+witness],list(range(10)))
    mat=DomainMatrix.from_Matrix(jac.xreplace(sub).applyfunc(cancel)).convert_to(K)
    skip=7 if k<7 else (9 if k==7 else 8)
    free=cols.index(Y if k==6 else F)
    rr=[j for j in range(10) if j!=skip]
    cc=[j for j in range(10) if j!=free]
    minor=mat.extract(rr,cc)
    det=minor.det()
    assert det
    inv=minor.inv()
    def lift(v,entry):
        u=[entry]*10
        for j,w in zip(cc,v.to_list()):u[j]=w[0]
        return u
    # Solve the nine retained rows through order two.
    q=lift(-inv*mat.extract(rr,[free]),K.one)
    assert (mat*DomainMatrix([[d] for d in q],(10,1),K)).is_zero_matrix
    v=[K.zero]*10
    def jet(rows,order):return coeff(rows,center,cols,q,v,order)
    t2=jet(chart1+[nine[witness]],2)
    v=lift(-inv*t2.extract(rr,[0]),K.zero)
    obs=t2+mat.extract(list(range(11)),cc)*(-inv*t2.extract(rr,[0]))
    assert obs.extract(rr,[0]).is_zero_matrix
    alpha=obs.to_list()[skip][0]
    if k<=6:
        # The lower orders vanish generically by v3.113 (65).
        assert not alpha
        t3=jet(chart1,3)
        alpha=(t3.extract([skip],[0])-mat.extract([skip],cc)*inv*t3.extract(rr,[0])).to_list()[0][0]
    assert alpha
    # A single cubic witnessing exact order two at all selected points.
    beta=obs.to_list()[10][0]
    funcs=[X,Y,X+U,U-V]
    if k!=5: funcs.append(U)
    if k!=4: funcs.append(V)
    if k!=8: funcs.append(U-1)
    if k!=7: funcs.append(V-1)
    if k!=6: funcs.append(U*Y+(X+U)*V)
    units=[val.xreplace(center) for val in funcs]+[extra,det.as_expr(),beta.as_expr()]
    def pol(val):return Poly(val,x,domain=QQ)
    numer=pol(alpha.numer.as_expr())
    exclude=[numer.diff(),pol(alpha.denom.as_expr())]
    for val in units:
        exclude.extend(pol(m) for m in cancel(val).as_numer_denom())
    # Keep the simple roots avoiding all forbidden factors and denominators.
    good=numer.sqf_part()
    for poly in exclude:
        good=good.exquo(good.gcd(poly))
    assert all(good.gcd(poly).is_one for poly in exclude)
    assert numer.rem(good).is_zero
    good=good.clear_denoms(convert=True)[1].primitive()[1]
    if good.LC()<0:good=-good
    assert (good.degree(),good.LC(),good.TC())==[
        (2,44,15),(2,14,5),(3,4900,2125),
        (16,95316541440,82280448),(16,43018905600,-335425536)
    ][k-4]
    print('V'+str(k),'normal',cols[free],'omit row',skip+1,
          'degree',good.degree(),'LC',good.LC(),'TC',good.TC())
    print('Coefficients in descending order:',*good.all_coeffs(),flush=True)
    return good.degree()

def run():
    nine=cubics()
    counts=[check(k,nine) for k in range(4,9)]
    assert counts==[2,2,3,16,16]
    print('Additional boundary weight at the first cubic:',2*sum(counts))
    return 2*sum(counts)

if __name__=='__main__':
    run()
