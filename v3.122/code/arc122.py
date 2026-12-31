"""Reconstruct the boundary checks (26)-(41) by Cramer minors and arc coefficients.

Use the earlier polynomial definitions from degree112.py. Read only the
three coefficient lists per center from cuts122.py, without executing it.
"""
import limit
from sympy import Matrix,Poly,QQ,S,symbols,cancel,expand,gcd_list
from sympy.polys.rings import ring
import degree112 as b
from ast import literal_eval, parse, Assign, Name
from pathlib import Path
source = Path(__file__).with_name('cuts122.py').read_text('utf-8')
points, = [literal_eval(node.value) for node in parse(source).body
           if isinstance(node, Assign) and len(node.targets) == 1
           and isinstance(node.targets[0], Name) and node.targets[0].id == 'POINTS']
assert set(points) == {1,2}
a,bb,h,j,o,i,l,f,X,Y,r,p,n = [v.as_expr() for v in (b.a,b.b,b.h,b.j,b.o,b.i,b.l,b.f,b.I0,b.L0,b.r,b.p,b.n)]
z,t=symbols('z T')
def hom(g):
    return expand(g.as_expr().subs({s:s/z for s in g.as_expr().free_symbols})*z**b.deg(g)).subs(n,1)
K,K1,L,P,Q=map(hom,(b.k1,b.k2,b.la,b.P,b.Q))
C=4*(h-r)**2*Y*z-L*l*l*Q
D=Y*(h-r)**2*(i+2*z)**2*P+(X+i+z)*(j+2*z-p)**2*l*l*Q
W=[K,K1,C,D]+[hom(g) for g in (b.u,b.e,b.v,b.w,b.d0,b.d1)]
cub=[hom(b.val(b.U1,0)),hom(b.val(b.U2,1))]+[hom(b.coeff(g,m)) for g,m in [(b.U3,0),(b.U3,1),(b.U4,0),(b.U4,1),(b.E,2),(b.RJ,4),(b.RH,4)]]
allvars=[a,bb,h,j,o,i,l,f,X,Y,r,p,z]
def minor(mat,rows,cols):
    return mat.extract(rows,cols).det(method='domain-ge').expand()
def coeff2(g,vec,cols,t0,params):
    R,tt,*_=ring([t]+params,QQ)
    data={v:R.from_expr(t0[v])+tt*R.from_expr(e) for e,v in zip(vec,cols)}
    data.update({v:R.from_expr(v) for v in params})
    return evalarc(g,data,R,tt)
def evalarc(g,data,R,tt):
    out=R.zero
    for powers,c in Poly(g,*allvars,domain=QQ).terms():
        d=R(c)
        for name,k in zip(allvars,powers):
            if k: d*=data[name]**k
        out+=d
    return out.coeff_wrt(tt,2).as_expr()
# On each center use the free parameters from (27). Coefficients are
# extracted from the original rows before the substitution n = 1.
for u in [1,2,3]:
    params=[[l,f,X],[j,f,X],[f,X,Y]][u-1]
    qj=[2-f,j,-f][u-1]; qi=[l,S.One,S.One][u-1]
    data={z:S.Zero,o:S.One,p:S.Zero,r:S.Zero,h:qj,j:qj,i:qi,l:qi,a:-qi,bb:-qi,Y:-X-qi}
    ctr={v:d for v,d in data.items() if v not in params}
    assert all(expand(g.xreplace(ctr))==0 for g in W+cub)
    cols=[v for v in allvars if v not in params]
    x=z if u<3 else p
    m=6 if u==1 else 9
    keep=[k for k in range(10) if k not in [7,m]]
    solved=[cols.index(v) for v in cols if v not in [a,x]]
    M=Matrix(W+cub).jacobian(cols).xreplace(ctr).applyfunc(expand)
    E=minor(M,keep,solved)
    raw=minor(M,keep+[m],solved+[cols.index(x)])
    fac=[l**3*(X+l)**2*(f-2)**4*(f-1)**2*(l-1),j**4*(X+1)**2*(f+j)*(f+j-2),Y**2*f**5*(X+1)*(X+Y+1)][u-1]
    S0=cancel(raw/fac)
    ca=Matrix(W[:4]+W[8:]+[L]+([Q] if u==3 else [])).jacobian(allvars).xreplace(ctr)
    closure=minor(ca,range(ca.rows),[[0,1,2,4,10,11,12],[0,2,4,5,10,11,12],[0,1,2,4,5,10,11,12]][u-1])
    q=Matrix([int(v in ([a,bb] if u==2 else [a,bb,h,j])) for v in cols])
    # Cramer minors give a kernel vector with free component E.
    w=Matrix([S.Zero]*10); w[cols.index(x)]=E
    for k,idx in enumerate(solved):
        w[idx]=-minor(M,keep,solved[:k]+[cols.index(x)]+solved[k+1:])
    c0=gcd_list(list(w));w=w.applyfunc(lambda y:cancel(y/c0))
    assert all(not expand(z0) for z0 in M[keep,:]*w)
    assert all(not expand(z0) for z0 in M[:10,:]*q)
    C1=Matrix([[2,3,5,7,11,13,17,19,23]])*M[10:,:]
    beta=expand((C1*q)[0])
    vv=(w*beta-q*(C1*w)[0]).applyfunc(expand)
    # The quadratic term on a straight arc gives half the Hessian
    # contraction because the first derivative vanishes.
    scaled=W[7]-W[6] if u<3 else (W[7]-W[6])*Y*f**2+(X+Y+1)*C/4
    assert all(not expand(v) for v in Matrix([scaled]).jacobian(cols).xreplace(ctr))
    assert coeff2(scaled,q,cols,ctr,params)==2*(1 if u<3 else Y*f**2)
    H=coeff2(scaled,vv,cols,ctr,params)
    L3=expand((M[10,:]*vv)[0])
    L2=expand((Matrix([[3,5,7,11,13,17,19,23,29]])*M[10:,:]*vv)[0])
    units=[X,Y,X+i,f,f-1,j,i,j-1]+[[l-1,Q],[j+f-2,j+f,Q],[X+Y+i]][u-1]
    units=[o0.xreplace(ctr) for o0 in units]+[E,fac,closure,L3,beta,w[cols.index(x)]]
    x0,x1,x2=params
    def plane(g):
        return Poly(g.subs(x2,3+5*x0+7*x1),x1,x0,domain=QQ)
    g1,g2=plane(S0),plane(H)
    R=g1.resultant(g2)
    # keep multiplicity 1 terms only
    s=R.sqf_list()[1][0][0]
    assert R.sqf_list()[1][0][1]==1
    ns=s.degree()
    for item in [g1,g2]:
        pol=Poly(item.as_expr(),x1).LC()
        s=s.exquo(s.gcd(Poly(pol,x0,domain=QQ)))
    for uu in units:
        s=s.exquo(s.gcd(g1.resultant(plane(uu))))
    summary=(g1.degree(),g2.degree(),R.degree(),ns,s.degree())
    assert summary == [(4,16,89,33,32),(5,16,112,42,42),(1,7,34,11,7)][u-1]
    print('V'+str(u), '19 rows vanish, leading coefficient 2, plane data',*summary,flush=True)
    if u>2:continue
    # Substitute via polynomial powers in the squarefree quotient.
    pm,ym,zm=[Poly.from_list(g,t,modulus=8191) for g in points[u]]
    assert pm.degree()==[47,60][u-1]
    assert pm.gcd(pm.diff()).degree()==0 and pm.LC()==1
    powtab=[[g.one]+[g.pow(k).rem(pm) for k in range(1,22)] for g in (Poly(t,t,modulus=8191),ym,zm)]
    def ev(g):
        p0=pm.zero
        for (a0,a1,a2),c in Poly(g,*params,domain=QQ).terms():
            p0+=(powtab[0][a0]*powtab[1][a1]*powtab[2][a2]).mul_ground(int(c.p)*pow(int(c.q),-1,8191)%8191)
        return p0.rem(pm)
    eqs=[S0,H,L2]
    assert all(ev(g).is_zero for g in eqs)
    assert all(pm.gcd(ev(g)).degree()==0 for g in units)
    derivs=[[ev(g.diff(name)) for name in params] for g in eqs]
    det=sum((derivs[0][ix]*(derivs[1][(ix+1)%3]*derivs[2][(ix+2)%3]-derivs[1][(ix+2)%3]*derivs[2][(ix+1)%3]) for ix in range(3)),pm.zero)
    assert det.gcd(pm).degree()==0
    print('V'+str(u),pm.degree(),'simple zeros,',len(units),'units, Jacobian verified',flush=True)
print('Curve degree at least 81, third cut at least 107. No third-cut weight used on V3.')
