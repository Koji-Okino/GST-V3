"""Exact degree-five closure on the reflection locus. No modular inference."""
import limit
from math import gcd, comb
from sympy import symbols, expand, Poly, ZZ
import degree112 as d

a,b,f,h,i,X,j,l,Y,n,o,r,p = [v.as_expr() for v in d.R.gens[1:]]
vars6 = (X,a,h,i,n,r)
t = symbols("t")
sub = {b:1-a, f:-1, j:-h-2, l:-i-2, o:-n-2, Y:X+i+1, p:-r}
def special(g):
    return expand(g.as_expr().xreplace(sub))

def equations():
    # Construct directly on the fixed locus, with J=H(1-t) etc.
    Q = a+h+i-2*n
    P = -Q
    la = 2*h+2*n+3
    A,B = t-a,t+a-1
    H,I,N = t*t+h*t+r*Q,t*t+i*t+X,t*t+n*t-r*X
    J,L,O = [expand(g.subs(t,1-t)) for g in (H,I,N)]
    y = X+i+1
    F0 = 2*O.subs(t,0)-J.subs(t,0)-y-(h+2)*(i+2)-2*a-1+(-n-2)*(P-2)
    F = t*t-t+F0
    W = -t+i+2*(1-a)+1-4*(n+1)
    def c(g,k):
        return expand(g).coeff(t,k)
    E = H*(t-1)*N-t*J*O-la*I*L
    RJ = J*(A*I*O-B*L*N)-A*B*F*(t-1)*N-L*O*F*W
    U1 = J*L+A*F*(t-1)-t*O*(2*t+P-2)
    slope = h+i+2-a
    Z0 = c(H*I-t*B*F-L*slope*t,2)
    U4 = H*I-t*B*F-L*(slope*t+Z0)
    k1 = 2*r*(h-r)+la*(i+2)
    rows = [c(RJ,5),k1,r*r*Q-la*y,c(U4,0),c(U1,0),c(U4,1),c(E,2),c(RJ,4),
            la*X-r*Z0,2*(h-r)*y+r*Q*(i+2),2*(h-r)*X+(i+2)*Z0,W.subs(t,0)*y**2-a*a*X]
    old = [d.v,d.k1,d.X1,d.d0,d.val(d.U1,0),d.coeff(d.U4,1),d.coeff(d.E,2),
           d.coeff(d.RJ,4),d.T,d.Y1,d.R0,d.val(d.W,0)*d.L0**2-d.a**2*d.I0]
    for u,v in zip(rows+[Q,P,la,H,I,N,J,L,O,F,W],old+[d.Q,d.P,d.la,d.H,d.I,d.N,d.J,d.L,d.O,d.F,d.W],strict=True):
        assert expand(u-special(v))==0
    return rows, [Q,y]

def vector(g):
    return {(sum(e),*e):int(w) for e,w in Poly(g,*vars6,domain=ZZ).terms() if w}

def reduce_row(x,piv):
    # Leading keys are compared in graded lexicographic order.
    while x and (key:=max(x)) in piv:
        p=piv[key]
        g=gcd(x[key],p[key])
        u,v=x[key]//g,p[key]//g
        if v!=1:
            x={k:w*v for k,w in x.items()}
        for k,w in p.items():
            z=x.get(k,0)-u*w
            if z:
                x[k]=z
            else:
                x.pop(k,None)
        if x:
            g=gcd(*x.values())
            if g>1:
                x={k:w//g for k,w in x.items()}
    return x

def mul(row,j):
    return {(k[0]+1,)+k[1:j]+(k[j]+1,)+k[j+1:]:v for k,v in row.items()}

def check():
    G,targets=equations()
    piv={}
    for g in G:
        x=reduce_row(vector(g),piv)
        assert x and max(x)[0]<=3
        piv[max(x)]=x
    print("Two expansions agree. Twelve independent input rows.")
    seen=set()
    trace=[]
    for D in range(3,6):
        while True:
            pool=sorted(k for k in piv if k[0]<D and k not in seen)
            if not pool:
                break
            for k in pool:
                seen.add(k)
                for jx in range(1,7):
                    x=reduce_row(mul(piv[k],jx),piv)
                    if x:
                        assert max(x)[0]<=D
                        piv[max(x)]=x
            trace.append((D,len(seen),len(piv)))
            print("Degree",D,"parents used",len(seen),"pivots",len(piv))
            if all(not reduce_row(vector(g),piv) for g in targets):
                assert trace==[(3,2,24),(4,24,119),(4,27,135),(5,135,423),(5,185,451)]
                assert len(piv)<=comb(11,5)==462
                print("Both targets reduce to zero: Q=a+h+i-2n and I(1)=X+i+1.")
                return
    raise AssertionError("Fixed-locus certificate failed.")

if __name__=='__main__':
    check()
