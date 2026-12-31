"""Residual curves on V1,V2,V3 and points on V1,V2.
The auxiliary plane calculations are over Q. Third-cut certificates are checked
over F_8191 by direct polynomial substitution and Jacobian tests.
"""
import limit
from boundary113 import (A,B,F,H,J,U,V,X,Y,T,z,variables,chart1,graph,lam,q0,exact)
from plane115 import cubics
from sympy import symbols, Matrix, expand, cancel, Poly, QQ, hessian, S
from functools import lru_cache
from sympy import isprime

# Descending coefficient lists for P, Y and Z in the third-cut tests.
POINTS={
    1:[[1, 1717, 5771, 5361, 3462, 6106, 7789, 6331, 4952, 6558, 2753, 6628, 6498, 6687, 2920, 6103, 2256, 3981, 1430, 581, 4025, 6975, 2280, 6843, 5679, 3168, 7958, 3083, 3584, 6341, 2618, 6511, 4821, 2507, 2984, 3588, 1613, 6790, 7474, 4292, 6789, 3115, 7446, 4763, 2698, 236, 7998, 5545],
       [4859, 4819, 1466, 2974, 6026, 2757, 5161, 7441, 2915, 2039, 5960, 7387, 5343, 4303, 6480, 7704, 810, 1410, 4887, 5252, 3229, 2103, 1628, 7411, 7438, 6128, 4073, 4826, 7251, 7009, 5161, 1211, 3176, 3026, 4062, 3764, 7340, 4288, 5750, 6547, 1778, 3679, 3186, 692, 2253, 3976, 8094],
       [4192, 6153, 7192, 3177, 8142, 2316, 2898, 5712, 183, 7133, 3653, 1122, 7009, 2022, 6493, 5764, 554, 2637, 8140, 1305, 7387, 39, 5646, 337, 2338, 7145, 1596, 5969, 40, 6497, 7446, 6522, 3805, 1512, 1462, 2643, 484, 3993, 603, 726, 5204, 7878, 624, 2753, 5131, 2901, 7645]],
    2:[[1, 1267, 6572, 4229, 7088, 1818, 1657, 6504, 6147, 2948, 7883, 7109, 5767, 7705, 6352, 4367, 7885, 4798, 6775, 2698, 5985, 2278, 7104, 4628, 1683, 3938, 4107, 5506, 3222, 7474, 1985, 6533, 6009, 8188, 1732, 620, 3070, 8140, 6505, 4830, 5147, 4141, 5339, 1117, 4996, 5163, 1367, 4556, 2987, 2603, 763, 2467, 160, 6082, 2839, 2858, 959, 6963, 7444, 151, 7647],
       [3649, 4977, 6872, 6380, 3813, 5438, 6745, 8085, 6570, 3075, 7813, 6295, 1095, 7660, 7971, 1786, 2819, 6197, 211, 2965, 2030, 3344, 979, 2303, 8027, 7647, 1960, 2227, 6572, 1537, 1730, 4426, 3753, 2154, 1170, 575, 6293, 3348, 964, 4762, 5310, 4542, 6135, 5018, 1270, 2306, 5258, 3164, 448, 3463, 931, 1532, 4200, 6976, 7804, 2590, 586, 2861, 5814, 6957],
       [1768, 5702, 2912, 963, 1690, 6787, 2513, 8065, 2056, 4150, 467, 6993, 622, 2459, 7008, 2941, 4861, 4675, 6623, 1485, 2541, 3818, 956, 7298, 5774, 1851, 1090, 916, 4379, 4772, 1829, 7512, 3549, 1021, 2689, 2287, 4165, 6562, 6324, 140, 2917, 5964, 2910, 375, 4413, 1718, 6684, 4339, 5053, 2030, 5085, 6255, 168, 2587, 6111, 4186, 2461, 8188, 4159, 4509]]
}

def calc(k):
    ctr=graph(k-1); rows=chart1+cubics()
    params=[a for a in variables if a not in ctr]
    cols=[a for a in variables if a in ctr]
    assert params==[[V,F,X],[J,F,X],[F,X,Y]][k-1]
    x=z if k<3 else T
    drop=6 if k==1 else 9
    kept=[i for i in range(10) if i not in (drop,7)]
    solved=[i for i,c in enumerate(cols) if c not in (A,x)]
    M=Matrix(rows).jacobian(cols).xreplace(ctr).applyfunc(expand)
    q=Matrix([int(c in ((A,B) if k==2 else (A,B,H,J))) for c in cols])
    N=exact(M.extract(kept,solved))
    vec=exact(-M.extract(kept,[cols.index(x)]))
    N,vec=N.unify(vec)
    m,d=N.solve_den(vec,method='rref')
    d=N.domain.to_sympy(d)
    w=Matrix([0]*10); w[cols.index(x)]=d
    for i,u in zip(solved,m.to_Matrix()):w[i]=u
    assert all(expand(t)==0 for t in M.extract(kept,range(10))*w)
    from sympy import gcd_list
    dw=gcd_list(list(w))
    w=w.applyfunc(lambda a:cancel(a/dw))
    rho=0 if k<3 else (X+Y+1)/(4*Y*F**2)
    h=(rows[7]-rows[6]+rho*rows[2])
    G=hessian(h,cols).xreplace(ctr)
    # direction vector v = C1(q)*w - C1(w)*q annihilates C1 
    weights=[2,3,5,7,11,13,17,19,23]
    C1=Matrix([weights])*M[10:,:]
    aw=expand((C1*w)[0]); aq=expand((C1*q)[0])
    v=(aq*w-aw*q).applyfunc(expand)
    from sympy.polys.rings import ring
    R,*_=ring(params,QQ)
    P=R.from_expr
    vv=[P(w) for w in v]
    H0=sum(P(cancel(G[i,j]*(Y*F**2 if k==3 else 1)))*vi*vj for i,vi in enumerate(vv) for j,vj in enumerate(vv) if vi and vj).as_expr()/2

    C2=M[10,:]
    sec=expand((C2*v)[0])
    fac=[V**3*(X+V)**2*(F-2)**4*(F-1)**2*(V-1),J**4*(X+1)**2*(F+J)*(F+J-2),Y**2*F**5*(X+1)*(X+Y+1)][k-1]
    D=M.extract(kept+[drop],solved+[cols.index(x)]).det(method='domain-ge')
    form=Poly(D,*params,domain=QQ).exquo(Poly(fac,*params,domain=QQ)).as_expr()
    closure=Matrix(rows[:4]+rows[8:10]+[lam]+([q0] if k==3 else [])).jacobian(variables).xreplace(ctr)
    pivots=[[0,1,2,4,10,11,12],[0,2,4,5,10,11,12],[0,1,2,4,5,10,11,12]][k-1]
    cdet=closure[:,pivots].det(method='domain-ge')
    units=[X,Y,X+U,F,F-1,J,U,J-1]
    units+=[[V-1,q0],[J+F-2,J+F,q0],[X+Y+U]][k-1]
    units=[S(g).xreplace(ctr) for g in units]+[fac,N.domain.to_sympy(N.det()),cdet,sec,aq,w[cols.index(x)]]
    assert all(expand(t)==0 for t in M.extract(kept,range(10))*w)
    assert all(expand(t)==0 for t in M[:10,:]*q)
    assert all(expand(t)==0 for t in C1*v)
    assert all(cancel(t)==0 for t in Matrix([h]).jacobian(cols).xreplace(ctr))
    assert w[0]==q[cols.index(x)]==0 and q[0]==1
    if k<3:
        # Choose a different second cubic, reserving row 1 for the third cut.
        comb=Matrix([[3,5,7,11,13,17,19,23,29]])*M[10:,:]
        extra=expand((comb*v)[0])
        return params,form,H0,units,extra
    return params,form,H0,units,None

def points(k,params,eqs,units):
    p=8191
    assert isprime(p)
    t=symbols('t')
    conv=lambda coeffs: Poly.from_list(coeffs,t,modulus=p)
    P,Y0,Z0=map(conv,POINTS[k])
    assert P.is_monic and P.is_sqf and P.degree()==[47,60][k-1]
    values=(Poly(t,t,modulus=p),Y0,Z0)
    @lru_cache(None)
    def mon(powers):
        if not any(powers):return P.one
        i=next(i for i,n in enumerate(powers) if n)
        pred=list(powers)
        pred[i]-=1
        return (values[i]*mon(tuple(pred))).rem(P)
    def evaluate(g):
        result=P.zero
        for powers,coeff in Poly(g,*params,domain=QQ).terms():
            a,b=coeff.as_numer_denom()
            assert int(b)%p
            result+=mon(powers).mul_ground((int(a)*pow(int(b),-1,p))%p)
        return result
    assert all(evaluate(g).is_zero for g in eqs)
    assert all(P.gcd(evaluate(g)).is_one for g in units)
    a,b,c,d,e,f,g,h,i=map(evaluate,Matrix(eqs).jacobian(params))
    det=a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
    assert P.gcd(det).is_one
    print('V'+str(k),'third cubic, transverse points modulo',p,':',P.degree(),flush=True)
    return P.degree()

def check(k):
    params,form,H0,units,extra=calc(k)
    # Auxiliary section in the ordered center parameters.
    a,b,c=params
    section={c:3+5*a+7*b}
    def pol(g):return Poly(g.xreplace(section),b,a,domain=QQ)
    L,D=map(pol,(form,H0))
    R=L.resultant(D)
    assert not R.is_zero
    good=R.sqf_part()
    good=good.exquo(good.gcd(R.diff()))
    simple=good.degree()
    for g in (L,D):
        lc=Poly(Poly(g.as_expr(),b).LC(),a,domain=QQ)
        good=good.exquo(good.gcd(lc))
    for u in units:
        good=good.exquo(good.gcd(L.resultant(pol(u))))
    assert R.rem(good).is_zero and good.gcd(R.diff()).is_one
    summary=(L.degree(),D.degree(),R.degree(),simple,good.degree())
    print('V'+str(k),'degrees in second parameter, resultant degree, simple, kept:',*summary,flush=True)
    assert summary==[(4,16,89,33,32),(5,16,112,42,42),(1,7,34,11,7)][k-1]
    third=points(k,params,[form,H0,extra],units) if k<3 else 0
    return good.degree(),third

if __name__=='__main__':
    ds,ps=zip(*(check(k) for k in (1,2,3)))
    assert ds==(32,42,7) and sum(ds)==81
    assert ps==(47,60,0) and sum(ps)==107
    print('Second cubic: additional weight',sum(ds))

    print('Third cubic: additional weight',sum(ps))
    B=15368-sum(ds)
    L=3*B-112-sum(ps)
    assert (B,L,L//2)==(15287,45642,22821)
    print('B, length, quotient:',B,L,L//2)
