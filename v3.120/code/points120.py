"""Third-cubic boundary points on V7 and V8.
Use curves120 from the same distribution. Every operation is exact.
"""
import limit
from sympy import Poly, QQ, cancel, degree, factor_list, resultant, subresultants
from curves120 import A, B, U, V, X, Y, compute, primitive

def third(k,det,alpha,bs):
    x,y,Z={7:(U,B,X),8:(V,A,Y)}[k]
    if k==7:
        X1,Y1=Z,(Z+x)*(y-x)/(2*x*x)
    else:
        X1,Y1=Z*(y-x)/(2*x*x)-1,Z
    i,l=(x,1) if k==7 else (1,x)
    b=0
    for h,w in zip(bs,[2,3,5,7,11,13,17,19,23],strict=True):
        b=cancel(b+w*h)
    a,da=cancel(alpha/(X1+i if k==7 else Y1)).as_numer_denom()
    b,db=b.as_numer_denom()
    d,dd=cancel(bs[k-7]+3*bs[6]).as_numer_denom()
    assert not d.has(Z)
    units=[x,x-1,X1,Y1,X1+i,i*Y1+(X1+i)*l,det,da,db,dd,bs[6]]
    L,R=subresultants(a,b,Z)[-2:]
    assert degree(L,Z)==1 and R==resultant(a,b,Z)
    M=Poly(L,Z).LC()
    s,r=subresultants(d,R,y)[-2:]
    assert r==resultant(d,R,y) and degree(s,y)==1
    degrees=(degree(a,Z),degree(b,Z),degree(d,y),degree(R,x),degree(R,y),degree(r,x))
    P=Poly(r,x,domain=QQ)
    H=P.sqf_part()
    def drop(h):
        nonlocal H
        H=H.exquo(H.gcd(Poly(h,x,domain=QQ)))
    drop(P.diff().as_expr())
    print("V"+str(k),"degrees",degrees,"simple roots",H.degree(),flush=True)
    for h in (d,R,s):drop(Poly(h,y).LC())
    # For any bad h, exclude x if d=0 and h=0 for some y and the
    # candidate Z given by the linear subresultant L. Factor for speed.
    for h in [M,Poly(a,Z).LC(),Poly(b,Z).LC()]+units:
        for v in cancel(h).as_numer_denom():
            for f,_ in factor_list(v)[1]:
                g=resultant(L,f,Z) if f.has(Z) else f
                drop(resultant(d,g,y))
    H=primitive(H)
    assert H.degree()==28 and P.rem(H).is_zero and H.gcd(P.diff()).is_one
    print("V"+str(k),"retained",H.degree())
    print("Descending coefficients:",*H.all_coeffs(),flush=True)
    return H.degree()

if __name__=="__main__":
    weights=[]
    for k in [7,8]:
        weights.append(2*third(k,*compute(k)))
    count=3*15458-sum(weights)
    assert count==46262
    print("Third cubic weight:",sum(weights),"length:",count,"quotient:",count//2)
