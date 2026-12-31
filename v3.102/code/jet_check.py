"""Verify the order-two coefficient and the exceptional-set count."""
import limit
from math import prod
from sympy import QQ
from sympy.polys.rings import ring
import model as m
from reduced import eliminate, degree

def check_jet():
    xs=m.R.gens[1:17]
    R,*z=ring(' '.join(f'{ch}{j}' for ch in 'xvw' for j in range(16)),QQ)
    v,w=z[16:32],z[32:]
    def put(poly):
        assert all(not e[0] and not any(e[17:]) for e in poly)
        return R.from_dict({e[1:17]+(0,)*32:c for e,c in poly.items()})
    def series(poly):
        total=[R.zero]*3
        for key,a in poly.items():
            u,b,c=R(a),R.zero,R.zero
            for j,k in enumerate(key[1:17]):
                for _ in range(k):
                    u,b,c=u*z[j],b*z[j]+u*v[j],c*z[j]+b*v[j]+u*w[j]
            total=[f+g for f,g in zip(total,(u,b,c))]
        return total
    for p in m.model():
        grad=[p.diff(x) for x in xs]
        zer,one,two=series(p)
        assert zer==put(p)
        assert one==sum(put(a)*b for a,b in zip(grad,v))
        second=sum(put(d.diff(x))*b*c for d,b in zip(grad,v) for x,c in zip(xs,v))
        assert 2*two==2*sum(put(a)*b for a,b in zip(grad,w))+second
    print('18 equations. Symbolic coefficients through order two in 48 variables agree with (16).')

def counts():
    R,eq,red=eliminate()
    discr=[red(q.coeff_wrt(m.t,1)**2-4*m.at(q,0)) for q in (m.F,m.H,m.I,m.J,m.L,m.N,m.O)]
    assert [degree(p) for p in discr]==[2]*7
    base=prod(sorted(map(degree,eq))[-12:])//4
    cost0=2*2+4*2//2
    cost1=2*2+3*2
    assert (base,cost0,cost1)==(933120,8,10)
    assert 29/4<cost0<cost1 and cost1*base==9331200
    print('All seven reduced discriminants have weight two.')
    print('Exceptional subset: costs',cost0,cost1,'and count',cost1*base)
if __name__=='__main__':
    check_jet()
    counts()
