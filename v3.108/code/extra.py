"""Three reflected pairs of surfaces on the lambda-nonzero chart."""
import limit
from centers import (a,b,h,i,j,l,n,o,f,r,p,z,X,Y,order,C,lam,P0,Q0,zeros,
                     quadratic,Matrix,Fr,sympify)
data={
 'Z':({z:0,p:0,i:0,b:0,X:0,f:-h,r:h,o:0,l:0,a:0,n:0},
      {h:2,j:3,Y:7},[8,11,12],-1053696,Fr(295,882)),
 'S':({z:0,p:0,i:0,b:0,X:0,f:n,h:n,o:n,l:n,a:-n,j:(n*n-2*r*n+2*r*r)/n},
      {n:1,r:2,Y:7},[8,12,15],1204224,Fr(-61,72)),
 'D':({z:0,p:0,i:0,b:0,X:0,f:n+o,h:n-o,j:n*(n-o)/o,l:0,r:n-o,a:(o**2-n**2)/n},
      {n:3,o:1,Y:7},[8,10,11],Fr(48291119104,729),Fr(1008469440,530242729))
}
def verify(label):
    d,sample,extra,minor,coefficient=data[label]
    cols=[x for x in order if x in d]
    point={x:sympify(x.xreplace(d)).xreplace(sample) for x in order}
    assert set(cols).isdisjoint(sample) and set(cols)|set(sample)==set(order)
    assert cols[0]==a and (lam*r).xreplace(point)!=0
    zeros(g.xreplace(d) for g in C)
    refl={a:z-b,b:z-a,f:-f-2*z,h:-j-2*z,j:-h-2*z,i:-l-2*z,
          l:-i-2*z,n:-o-2*z,o:-n-2*z,X:Y+l+z,Y:X+i+z,r:-p,p:-r}
    zeros(g.xreplace(refl).xreplace(d) for g in C)
    eq=[0,1,2,4,5,6,7,*extra]
    full=Matrix(C).jacobian(cols).xreplace(d)
    zeros(full[3,:])
    M=full.xreplace(sample)
    sub=M[eq,1:]
    assert sub.det()==minor
    q=Matrix([1,*(-sub.inv()*M[eq,0])])
    if label=='Z':
        assert q==Matrix([1,1,0,0,0,0,1,0,0,0,0])
        zeros(full*q)
        delta=dict(zip(cols,[0,*(-sub.inv()*quadratic(C,eq,cols,point,q))],strict=True))
        assert (delta[p],delta[z],delta[X]+delta[i]+delta[z])==(Fr(4,7),Fr(2,21),Fr(-1,12))
        value=delta[p]**2*P0.xreplace(point)+lam.xreplace(point)*delta[z]*(delta[X]+delta[i]+delta[z])
    else:
        value=quadratic(C,[3],cols,point,q)[0]
    assert value==coefficient
    print(label,'minor',minor,'leading term',value,'order',4 if label=='Z' else 2)


def separation():
    """Exhibit nonzero equations on dense parametrizations, including reflections."""
    from centers import centers
    from sympy import cancel, I as imaginary

    refl={a:z-b,b:z-a,f:-f-2*z,h:-j-2*z,j:-h-2*z,i:-l-2*z,
          l:-i-2*z,n:-o-2*z,o:-n-2*z,X:Y+l+z,Y:X+i+z,r:-p,p:-r}
    assert all(t.xreplace(refl).xreplace(refl)==t for t in order)
    charts={key:d for key,(_,d) in centers.items()}
    charts.update({key:row[0] for key,row in data.items()})
    assert len(charts)==9
    points,eqs={},{}
    for key,d in charts.items():
        # x=d[x] is rational in the free coordinates. Each cleared equation
        # vanishes on the entire closure, including any chart boundary.
        point={t:sympify(t.xreplace(d)) for t in order}
        rows=[cancel(t-expr).as_numer_denom()[0] for t,expr in d.items()]
        assert all(t.free_symbols.isdisjoint(d) for t in point.values())
        points[key]=point
        eqs[key]=rows
        reflected={t:sympify(t.xreplace(refl).xreplace(point)) for t in order}
        if key=='Q':
            zeros(g.xreplace(reflected) for g in rows)
        else:
            points[key+"'"]=reflected
            eqs[key+"'"]=[g.xreplace(refl) for g in rows]
    assert len(points)==len(eqs)==17

    # Necessary equations suffice for exclusion. No assertion that the
    # following shortened lists generate the respective defining ideals.
    old={'Lambda':[z,a,b,n,o,i,l,r,p],                    # [4], (48)
         'Omega':[z,i,l,r,p,n,o,f,j+h,a*b-h*(a-b)],     # [3], (55)
         'Gamma':[r,p,i,l,n-o,h-j,h+f-2*n],             # [2], (46)
         'GammaPrime':[r,p,h,j,n,o,f,a+l,b+i]}           # [2], (54)
    # Homogeneous consequences of [2], (50) and (57a).
    for k,extra in enumerate(([i-l,j+f-2*n],[i-n,l-n],[i-n,l-n,j+f],
                              [j-n,f-n,l],[j-n,f-n,i],[j-n,f-n],
                              [j-n,f-n,l-n],[j-n,f-n,i-n]),1):
        old['V'+str(k)]=[r,p,n-o,h-j,*extra]
    for k,extra in enumerate(([h,j],[h,j],[h-n,j-n,f-n],[h-n,j-n,f-n]),1):
        old['Pi'+str(k)]=[r,p,n-o,*extra]
    for k,extra in enumerate(([a,l],[b,i]),1):           # [1], (33)
        old['S'+str(k)]=[r,p,h,j,n,o,f,*extra]
    # [3], (57)-(62). A proportional row with X and Y free.
    coords=[a,b,f,h,j,n,o,i,l,r,p]
    def plane(values,pivot):
        assert values[coords.index(pivot)]==1
        return [z]+[t-v*pivot for t,v in zip(coords,values,strict=True) if t!=pivot]
    old['Xi']=plane([0,0,0,2,-2,1,-1,0,0,0,0],n)
    for k,t in enumerate((imaginary,-imaginary)):
        old['A'+str(k)]=plane([2*t,-2,0,0,2*t,1,0,0,0,0,0],n)
        old['B'+str(k)]=plane([-2,2*t,0,2*t,0,0,1,0,0,0,0],o)
    assert len(old)==23
    counts=[0,0]
    for key,point in points.items():
        zeros(g.xreplace(point) for g in eqs[key])
        for group,targets in enumerate((eqs,old)):
            for target,ideal in targets.items():
                if group==0 and key==target:
                    continue
                assert any(cancel(g.xreplace(point))!=0 for g in ideal),(key,target)
                counts[group]+=1
    assert counts==[272,391]
    print('Generic noncontainment: 272 ordered pairs of new centers, 391 comparisons with 23 earlier centers.')

if __name__=='__main__':
    for label in data:
        verify(label)
    separation()
