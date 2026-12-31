"""Exact elimination for the reflection t -> 1-t. Run with assertions enabled."""
import limit
import sympy as s

if not __debug__:
    raise RuntimeError("Run without -O.")
u,r,p,q,w,n,m,h,k,f,x,y,z=s.symbols('u r p q w n m h k f x y z')
A,B,G,K=u+r,u-r,u+1,u-1
I,L=u*u+p*u+q,u*u-p*u+q
H,J=u*u+h*u+k,u*u-h*u+k
N,O=u*u+n*u+m,u*u-n*u+m
F,W=u*u+f,w-u


def det(forms,unknowns):
    """Coefficient determinant, with constants in the last column."""
    a,b=s.linear_eq_to_matrix(forms,*unknowns)
    return a.row_join(-b).det(method='domain-ge')


def pair(poly):
    rem=s.rem(poly,I,u).expand()
    return [rem.coeff(u,j) for j in [0,1]]


def exact(poly,divisor,*gens):
    return s.Poly(poly,*gens,domain=s.QQ).exquo(
        s.Poly(divisor,*gens,domain=s.QQ)).primitive()[1].as_expr()


def main():
    # Original monic factors are transferred to u=2t-1 with their degrees.
    # w is the intercept of W, x,y,z are the three elimination coordinates.
    change={r:1+x*z, p:z*(1-y)/2, q:z*(1+y)/2-1, w:2*x*x*y*z-1}
    D=L**2*W+A**2*I*K
    quotient,rem=s.div(D,G,u)
    assert s.expand(rem.subs(change))==0
    d=[quotient.coeff(u,j) for j in range(4)]
    M=s.expand(d[3]*d[0]-d[1]*d[2])
    U=det(pair(L*O*W+2*A*B*K*N)+[(A*I*O+B*L*N).subs(u,1)], (n,m))
    first=pair(J*L-A*F*K)+[(H*I+B*F*G).subs(u,1)]
    V=det(first+[(q*w+r*r)*f-2*r*q*k],(h,k,f))
    T=det(first+[pair(H*L*L*W+2*A*A*B*F*G*K)[0]],(h,k,f))
    divs=[z**3*(y-1), y*z**5, z**3*(y-1)*(y*z+z-2),
          z**6*(y-1)**2*(y*z+z-2)]
    E=[exact(a.subs(change),b,x,y,z) for a,b in zip([M,U,V,T],divs)]
    degree=[s.Poly(a,x,y,z).degree_list() for a in E]
    print('Four reduced polynomials, degrees in x,y,z:',degree)
    assert degree==[(4,4,2),(5,6,3),(3,4,3),(4,6,3)]
    a=2*x+y+1
    divs=[(y-1)**4*a**2*x**5,a**2*x**2,(y-1)**2*a*x]
    R=[exact(s.resultant(e,E[0],z),d,x,y) for e,d in zip(E[1:],divs)]
    degree=[s.Poly(a,x,y).degree_list() for a in R]
    print('Three reduced resultants, degrees in x,y:',degree)
    assert degree==[(12,11),(12,12),(16,15)]
    B1,B3=[s.Poly(s.resultant(R[1],e,y),x,domain=s.QQ) for e in (R[0],R[2])]
    print('Degrees after eliminating y:',B1.degree(),B3.degree())
    assert (B1.degree(),B3.degree())==(276,372)
    g=B1.gcd(B3)
    expected=x**12*(x+1)**8*(2*x+1)**4*(4*x*x+2*x-1)**41
    assert g.monic()==s.Poly(expected,x,domain=s.QQ).monic()
    print('Univariate gcd verified up to scale: x^12 (x+1)^8 (2x+1)^4 (4x^2+2x-1)^41.')
    root=s.sqrt(5)
    field=s.QQ.algebraic_field(root)
    alpha=(root-1)/4
    def poly_y(e):
        return s.Poly(s.rem(e,4*x*x+2*x-1,x).subs(x,alpha),y,domain=field)
    g=poly_y(R[1]).gcd(poly_y(R[2]))
    phi=(1+root)/2
    eta=(37+root)/31
    expected=(y-phi)**2*(y-eta)**2*(y+phi-1)**3*(y+phi)**4
    assert g.monic()==s.Poly(expected,y,domain=field).monic()
    print('At x=(sqrt(5)-1)/4 the only positive y candidates are (1+sqrt(5))/2 and (37+sqrt(5))/31.')
    for j,value in enumerate((phi,eta)):
        g=s.Poly(0,z,domain=field)
        for e in E:
            g=g.gcd(s.Poly(e.subs({x:alpha,y:value}),z,domain=field))
        target=1 if not j else z+(274+130*root)/19
        assert g.monic()==s.Poly(target,z,domain=field).monic()
        print('Case',j+1,'gcd in z:',target)
    special={x:alpha,y:eta,z:-(274+130*root)/19}
    assert s.expand((w-r).subs(change).subs(special))==0
    print('The last value gives W(r)=0. No reflection-invariant realization.')


if __name__=='__main__':
    main()
