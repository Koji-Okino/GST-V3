"""Transverse minors and jets of additional components at infinity."""
import limit
from nodes import (A as a, B as b, H as h, J as j, I as i, L as l, N as n,
                   O as o, R as r, T as p, F as f, Z as z, X, Y,
                   k1, k2, x1, x2, u, e, v, w, cs, lam, P0, Q0)
from sympy import Matrix, Rational as Fr, sympify, symbols, factor, cancel

# Axis order and local chart rows. Indices 8 through 16 follow (43) of GST v3.106.
order = [a,b,h,i,j,l,n,o,f,r,p,z,X,Y]
Jp,Hp,I1 = j+2*z-p,h-r,X+i+z
Zp = 4*Jp**2*I1*z+lam*(i+2*z)**2*P0
D  = Y*Hp**2*(i+2*z)**2*P0+I1*Jp**2*l**2*Q0
tail = [u,e,v,w]+cs
A = [k1,k2,x1,Zp]+tail
B = [k1,k2,Zp,D]+tail
C = [k1,k2,x1,x2]+tail
Xq = l*(l-n)/h
centers = {
    'R': (A, {z:0,r:n,p:0,j:n,b:0,o:n,X:0,i:0,h:n,f:n}),
    'T': (B, {z:0,r:0,p:0,j:f,h:f,n:0,o:0,a:0,l:0,b:i,Y:0}),
    'U': (A, {z:0,r:h,p:0,j:h,b:0,o:n,X:0,a:0,i:0,l:0,f:2*n-h}),
    'V': (A, {z:0,r:h,p:0,j:h,b:-n,o:n,X:0,a:-n,i:n,l:n,f:-h}),
    'W': (A, {z:0,r:n,p:0,j:n,b:i,o:n,X:0,a:-n,h:n,l:n,f:n}),
    'Q': (C, {z:0,r:h,p:h,j:h,b:-l,a:-l,o:n,Y:-Xq-l,f:2*n-h-2*l,i:l,X:Xq})
}
test = {
    'R':{n:1,a:5,l:3,Y:7}, 'T':{i:2,f:3,X:5}, 'U':{h:3,n:1,Y:7},
    'V':{h:3,n:1,Y:7}, 'W':{n:1,i:2,Y:7}, 'Q':{h:5,n:1,l:4}
}
def zeros(items):
    for val in items:
        assert cancel(val)==0, val

def transverse(label):
    rows,d=centers[label]
    cols=[x for x in order if x in d]
    sample=test[label]
    assert set(cols).isdisjoint(sample) and set(cols)|set(sample)==set(order)
    zeros(g.xreplace(d) for g in rows+[x1,x2,lam])
    # Under the involution, the same rows of the original system vanish.
    refl={a:z-b,b:z-a,f:-f-2*z,h:-j-2*z,j:-h-2*z,i:-l-2*z,
          l:-i-2*z,n:-o-2*z,o:-n-2*z,X:Y+l+z,Y:X+i+z,r:-p,p:-r}
    zeros(g.xreplace(refl).xreplace(d) for g in C)
    units= r*Jp if rows is A else (Jp*Hp*I1 if rows is B else r*p)
    assert units.xreplace(d).xreplace(sample)!=0
    M=Matrix(rows).jacobian(cols).xreplace(d)
    if label=='R':
        zeros(M[3,:])
    if label=='U':
        zeros(M*Matrix([(h-2*n)/h,(h-n)/h,(h-n)/h,0,1,0,0,0,0,0,0]))
        zeros(M*Matrix([1,1,0,0,0,0,1,0,0,0,0]))
    if label=='V':
        zeros((Y+n)*M[3,:]+4*h**2*n*(M[7,:]-M[6,:]))
    if label=='W':
        d0=(i+n)*(3*i+n)
        zeros(M*Matrix([-(3*i**2-n**2)/(i*(3*i+n)),2*i/(i+n),1,
                        (3*i**2+n**2)/d0,(i-n)/i,4*i*n/d0,(i-n)/(i+n),1,0,0,0]))
    if label=='Q':
        zeros(M[7,:]-M[6,:])
    if label=='T':
        val=M[[*range(8),9,10,13],:].det(method='domain-ge')
        zeros([val-128*X*f**11*i**6*(X+i)*(4*f-3*i)])
    point={x:sympify(x.xreplace(d)).xreplace(sample) for x in order}
    return rows,cols,point,M.xreplace(sample)

def quadratic(rows,idx,cols,point,direction):
    # Coefficients of s^2 after the straight substitution.
    s=symbols('s')
    arc=point|{x:point[x]+s*t for x,t in zip(cols,direction,strict=True)}
    return Matrix([rows[k].xreplace(arc).expand().coeff(s,2) for k in idx])

def check(label,extra,omit,free,minor,coeff):
    rows,cols,point,M=transverse(label)
    selected=[*range(8),*extra]
    eq=[k for k in selected if k!=omit]
    dep=[k for k,x in enumerate(cols) if x!=free]
    B0=M[eq,dep]
    assert B0.det()==minor
    if free is None:
        print(label,'minor',minor,'length 1')
        return
    q=M[selected,:].nullspace()
    assert len(q)==1
    q=q[0]/q[0][cols.index(free)]
    quad=quadratic(rows,selected,cols,point,q)
    delta=-B0.inv()*quad[[selected.index(k) for k in eq],:]
    residual=quad[selected.index(omit)]+(M[omit,dep]*delta)[0]
    assert residual==coeff,(residual,coeff,q,quad)
    print(label,'minor',minor,'quadratic coefficient',residual,'length 2')

def binary():
    rows,cols,point,M=transverse('U')
    eq=[0,1,2,4,5,6,7,12,14]
    dep=[k for k,x in enumerate(cols) if x not in (l,f)]
    B0=M[eq,dep]
    assert B0.det()==-20575296
    x,y=symbols('x y')
    q=Matrix([x/3+y,2*x/3+y,2*x/3,0,x,0,y,0,0,0,0])
    zeros(M*q)
    quad=quadratic(rows,eq+[9],cols,point,q)
    delta=-B0.inv()*quad[:-1,:]
    res=factor(quad[-1]+(M[9,dep]*delta)[0])
    z2=factor(delta[dep.index(cols.index(z))])
    assert cancel(z2-2*(4*x+3*y)**2/63)==0
    # lambda and z have zero linear part. Only 4 Jp^2 I1 z contributes in degree 3.
    assert cancel(lam.xreplace(dict(zip(cols,q,strict=True))).subs(h,0).subs(n,0))==0
    cubic=factor(4*point[j]**2*(2*x/3)*z2)
    zeros([res-(2*x+3*y)*(8*x+3*y)/9,cubic-16*x*(4*x+3*y)**2/21])
    assert res.subs(x,0)!=0 and res.subs(y,-4*x/3)!=0
    print('U minor',B0.det(),'residuals',res,cubic,'length 6')

if __name__=='__main__':
    check('R',[8,10],3,b,-745472,Fr(660,637))
    check('T',[9,10,13],None,None,304749527040,None)
    binary()
    check('V',[8,11,12],3,a,-227598336,Fr(549,2401))
    check('W',[8,9,12],8,a,1655808,Fr(16,1089))
    check('Q',[8,9,10],6,a,-38400000000,Fr(-1801,8))
    print('All original equations and the reflected centers verified.')
