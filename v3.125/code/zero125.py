"""Zero endpoint constants in the constant-h case. Exact integer elimination."""
import limit
from sympy import QQ,ZZ,Poly,symbols,groebner,resultant,factor

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

u,v,X,Y=symbols("u v X Y")
A=u**2-1+2*u*(1-u)*X-X**2
B=v**2-1+2*v*(1-v)*Y-Y**2
R=(u**2+v**2)*X*Y-u-v+X+Y
K=X*(1+u*u)+1-2*u
H=Y*(1+v*v)+1-2*v
M=u*u*(2*X*Y-1)+v*v*X*X*Y
N=v*v*(2*X*Y-1)+u*u*X*Y*Y
C=X*X*N*H+K*Y*Y*M
D=((2*X-1)*H+(2*Y-1)*K)*N-K*Y*Y*(u*u*X*H-K*v*v*Y)

def norm(f):
    return Poly(resultant(resultant(f,A,X),B,Y),v,u,domain=ZZ)

def res(F,G):
    """Res_v(F,G) by integer interpolation through the Sylvester degree bound."""
    n=F.degree(v)*G.degree(u)+G.degree(v)*F.degree(u)
    assert n==576
    values=[]
    for i in range(2,n+3):
        f,g=F.eval(u,i),G.eval(u,i)
        assert f.degree()==F.degree(v) and g.degree()==G.degree(v)
        values.append(int(f.resultant(g)))
    # Newton coefficients at 2,3,...,n+2.
    coefficients=[]
    factorial=1
    for j in range(n+1):
        value,rem=divmod(values[0],factorial)
        assert rem==0
        coefficients.append(value)
        values=[b-a for a,b in zip(values,values[1:])]
        factorial*=j+1
    # Backwards Horner in the Newton basis, coefficients in ascending order.
    out=[coefficients[-1]]
    for i in range(n-1,-1,-1):
        out=[a-(i+2)*b for a,b in zip([coefficients[i]]+out,out+[0])]
    result=Poly.from_list(out[::-1],u,domain=QQ)
    for i in (-7, 579):
        f,g=F.eval(u,i),G.eval(u,i)
        assert f.degree()==F.degree(v) and g.degree()==G.degree(v)
        assert result.eval(i)==int(f.resultant(g))
    return result

def reflection_checks():
    # Reflection of the normalized system in (23)-(24).
    def swap(t):
        return t.xreplace({u:v, v:u, X:Y, Y:X})
    assert swap(A)==B and swap(K)==H and swap(M)==N
    assert (swap(R)-R).expand()==0 and (swap(C)-C).expand()==0
    T=(2*X-1)*H+(2*Y-1)*K
    assert (K*Y**2*swap(D)+H*X**2*D-T*C).expand()==0
    print("Reflection of (23)-(24) and the identity after (25) checked.")

def reverse_elimination(norms,common):
    # Supplementary check. Keep the original D and eliminate u instead.
    # Rename v to u and u to v after forming the inner resultants.
    a,b,c=[Poly(t.as_expr().xreplace({u:v,v:u}),v,u,domain=ZZ) for t in norms]
    P,Q=res(a,b),res(a,c)
    assert (P.degree(),Q.degree())==(476,504)
    extra=Poly((u-1)**22*(u+1)**10,u,domain=QQ)
    assert P.gcd(Q).monic()==common*extra
    for sign in (-1,1):
        assert list(groebner([A,B,R,C,D,v-sign],X,Y,u,v,order="lex",domain=QQ))==[1]
    print("Reverse elimination: degrees 476 504, extra factors (v-1)^22 (v+1)^10.")
    print("Both specializations v = -1 and v = 1 give the unit ideal.")

def tests():
    # Check the change of variables in (23)-(24) directly from the quotients.
    import cubics122 as raw
    from sympy import cancel
    q=raw.q
    take={raw.x:X,raw.y:q*Y,raw.p:1}
    a0,a1,b0,b1,h1,c1,e1=[f.coeff(raw.r,i).xreplace(take) for f,i in
        [(raw.a,0),(raw.a,1),(raw.b,0),(raw.b,1),(raw.h,1),
         (raw.c,1),(raw.d+raw.b,1)]]
    assert all(cancel(t)==0 for t in (a0-A,b0-q*q*B,a1-q*M,b1-q*q*N,
                                      h1-a0-b0-2*q*R,raw.relation.xreplace(take)-K+q*H))
    k=-q*q*Y*Y/X**2
    delta=(2*X+2*q*Y-1-q)/K
    assert cancel((X**2*H*(b1-k*a1)/q**2).subs(q,K/H)-C)==0
    assert cancel((K*H*(delta*b1+k*c1-e1)/q**2).subs(q,K/H)-D)==0
    print("Coefficient identities and both cleared equations in (23)-(24) checked.")
    reflection_checks()
    a,b,c=map(norm,(R,C,D))
    assert [p.degree_list() for p in (a,b,c)]==[(12,12),(24,24),(24,24)]
    P,Q=res(a,b),res(a,c)
    assert (P.degree(),Q.degree())==(476,472)
    print("Degrees of the final resultants:",P.degree(),Q.degree())
    f=lambda t:t*t-2*t+2
    g=lambda t:t*t-t-1
    common=P.gcd(Q).monic()
    assert common==Poly(u**40*f(u)**4*g(u)**3,u,domain=QQ)
    print("Monic gcd:",factor(common.as_expr()))
    for i,L in enumerate((f,g)):
        for j,T in enumerate((f,g)):
            basis=list(groebner([A,B,R,C,D,L(u),T(v)],X,Y,u,v,
                                order='lex',domain=QQ))
            expected=[1]
            if i==j==0:
                expected=[X-1,Y-1,u+v-2,f(v)]
            if i==j==1:
                expected=[X-v+1,Y-v+1,u-v,g(v)]
            assert basis==expected
            print(i+1,j+1,basis)
    reverse_elimination((a,b,c),common)

if __name__=='__main__':
    tests()
