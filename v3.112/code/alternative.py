"""Optional check of the five-element presentation in review 127, Section 7.

Specialize h=i=c=0 first. Eliminate b,o,n with Q_+(0) and the first
two relations in (41). Keep the full set of coefficient equations for
this case. This is separate from the proof calculation in partials.py.
"""
import limit
from sympy import QQ, Poly, expand, groebner, symbols

def main():
    t,u,f,l,j,p=symbols('t u f l j p')
    # No division by a polynomial in the variables.
    n=j-j*p+l*p+p**2-p
    o=p*(1+l)-1
    b=f+2-2*n
    lam=-j-1+n-o
    assert expand(p*(j+2-p)+lam)==0
    assert expand(p*(1+l)-1-o)==0
    assert expand(f-b+2-2*n)==0
    assert expand(n-l-(p-1)*(p+l-j))==0
    A=G=t
    B=t-b
    K=t-1
    H=I=t**2
    F,J,L,N,O=[t*(t+x) for x in (f,j,l,n,o)]
    P=2*t+j+l+f-1-2*o
    Q=2*t
    S=(j+l-f+1)*t+j*l+f
    Z=(b-f)*t
    W=-t+2*b+1-2*(n-o)
    V=t-l-2*(n-o)
    D=A*I*O-B*L*N
    identities=[
        H*K*N-G*J*O-lam*I*L,
        J*L+A*F*K-G*O*P,
        H*I+B*F*G-K*N*Q,
        J*L-A*F*K-I*S,
        H*I-B*F*G-L*Z,
        J*D-A*B*F*K*N-L*O*F*W,
        H*D+A*B*F*G*O-I*N*F*V,
    ]
    equations=[c for g in identities for c in Poly(expand(g),t).all_coeffs()]
    equations.extend([p*P.subs(t,1)-1-j, p-(b-1)*(1+n),
                      (1-b)**2*(1+l)-V.subs(t,1),
                      2*(1+j)-(1+l)*(1+f)*W.subs(t,1),u*lam-1])
    equations=[g for g in map(expand,equations) if g!=0]
    basis=groebner(equations,u,f,l,j,p,domain=QQ,order='grevlex')
    assert len(basis)==5 and p-1 in list(basis)
    assert not basis.reduce(expand((1+l)*(n-l)))[1]
    print('Exceptional branch with variables u,f,l,j,p and',len(equations),'nonzero equations.')
    print('Basis:',list(basis))
    print('n-l=(p-1)*(p+l-j). Remainder of (1+l)*(n-l): 0.')

if __name__=='__main__':
    main()
