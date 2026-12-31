"""Coefficient tests in Sections 5 and 6, with exact arithmetic over Q."""
import limit
from sympy import symbols, Poly, QQ, expand, groebner, Rational, rem, gcd, Matrix, cancel, resultant

s,f,h,i,j,l,n,o,c,a,b,H0,I0,J0,L0,F0,N0,O0,Z0,S0,Z1,S1 = symbols(
    's f h i j l n o c a b H0 I0 J0 L0 F0 N0 O0 Z0 S0 Z1 S1')
def coeff(p,k):
    return expand(p).coeff(s,k)

def compare():
    F,H,I,J,L,N,O=[s*s+s*z+w for z,w in zip((f,h,i,j,l,n,o),(F0,H0,I0,J0,L0,N0,O0))]
    K=s-1
    lam=h-j-1+n-o
    E=H*K*N-s*J*O-lam*I*L
    assert expand(coeff(E,3)-((h-j)*n+j*(n-o)-lam*(i+l)))==N0+H0-O0-J0-h-n
    T1=H*I-s*(s-b)*F-L*(Z1*s+Z0)
    T2=J*L-(s-a)*F*K-I*(S1*s+S0)
    assert expand(coeff(T1,2)-h*i+l*Z1)==H0+I0-F0+b*f-Z0
    assert expand(coeff(T2,2)-j*l+i*S1)==J0+L0-F0+a*f+f-a-S0
    # Contradiction in the last simple-contact branch, i normalized to 1.
    diff=-Rational(1,2)/Rational(3,2)
    assert diff+Rational(1,2)==Rational(1,6)
    assert 2*diff+2==Rational(4,3)
    # Differences of the three pairs of orders in (40).
    assert Matrix([[1,0,-1],[1,-1,0],[0,1,1]]).det()!=0
    print('Section 5: order differences and coefficients of degrees 3, 2, 2 checked.')
    print('With i normalized to 1 the three leading constants are -1/3, 1/6, 4/3.')

def rescale_check():
    # The u<e branch, obtained from (44) upon putting l=e.
    u,e,d,r = symbols('u e d r')
    xh,xf,xn,la = [z.subs(r,e).expand() for z in (d+u-r,d+e-r,e+d-u,2*d-e)]
    assert xh==d+u-e and xf==d
    assert expand(d-xh)==e-u and expand(xn-d)==e-u
    assert expand(xn-e)==d-u and expand(e-la)==2*(e-d)
    # b is the scale, s the new variable. Keep the constant terms symbolic.
    # After the slope substitutions the terms retained here have degree 2 in b.
    t=b*s
    z_raw=(b*h+b*i-b*f+b)*t+Z0
    s_raw=(b*j+b*l-b*f+a+1)*t+S0
    for raw,want in [(z_raw,(h+i-f+1)*s),(s_raw,(j+l-f)*s)]:
        pol=Poly(raw,b)
        assert pol.degree()==2 and pol.nth(2)==want.expand()
    F,H,I,J,L=[t**2+t*b*y+x for x,y in zip((F0,H0,I0,J0,L0),(f,h,i,j,l))]
    E4=H*I-t*(t-b)*F-L*z_raw
    E5=J*L-(t-a)*F*(t-1)-I*s_raw
    F,H,I,J,L=[s*(s+y) for y in (f,h,i,j,l)]
    for raw,want in [(E4,H*I-s*(s-1)*F-L*(h+i-f+1)*s),
                     (E5,J*L-s*s*F-I*(j+l-f)*s)]:
        pol=Poly(raw,b)
        assert pol.degree()<=4 and expand(pol.nth(4)-want)==0
    print('Section 6: u<e order differences, b^2 for Z,S and b^4 for rows 4,5 of (8) checked.')

def alternate(rows,sub):
    # An elimination using just coefficients of rows 1,4,5 of (8).
    # The slope l is nonzero by (44) and the chosen orientation.
    E1,E4,E5=[rows[k].subs(sub) for k in (0,3,4)]
    X=cancel(-2*coeff(E1,2)/l)
    Y=2*coeff(E1,3)
    U=coeff(E4,2)
    V=coeff(E5,2)
    assert expand(2*U-X-Y-(h-1)*(i*l-h))==0
    # If h != 1 then h=i*l. U=0 leaves i=1 or i*l+2*i+1=0.
    assert expand(U.subs(h,i*l)-l*(i-1)*(i*l+2*i+1))==0
    assert expand(V.subs(h,i*l).subs(i,1)-3*(1-l))==0
    # i=1 would imply l=h=1. In the other case i cannot vanish.
    P,Q=[cancel(i**2*z.subs(h,-2*i-1).subs(l,-2-1/i)) for z in (X,V)]
    assert expand(P-(i**2+2*i-1)*(5*i**2+2*i-1))==0
    assert expand(Q+(i+1)*(2*i**4-3*i**3-5*i**2-i+1))==0
    assert resultant(P,Q,i)==15552
    # Therefore h=1. Then U=X=0 yields i=l and the quadratic in (48).
    assert expand(U.subs(h,1)-2*(i-l))==0
    assert expand(X.subs({h:1,l:i})-4*(i**2+3*i+1))==0
    print('Alternative elimination: resultant 15552, h=1, i=l, i^2+3*i+1=0.')

def scaled():
    A=G=K=s
    B=s-1
    F,H,I,J,L,N=[s*(s+y) for y in (f,h,i,j,l,n)]
    O=s*s+o*s+c
    D=n-o
    lam=h-j+D
    Z=(h+i-f+1)*s
    S=(j+l-f)*s
    V=s-l-2*D
    linear=[h+i+f-1-2*n,j+l+f-2*o,i+2-2*D]
    rows=[H*K*N-G*J*O-lam*I*L,H*I+G*B*F-2*s*K*N,J*L+A*F*K-2*s*G*O,
          H*I-G*B*F-L*Z,J*L-A*F*K-I*S]
    low=linear+[coeff(p,2) for p in rows[1:3]]
    sub={f:h*i,j:h-3-l,n:(h+i+h*i-1)/2,o:(h*i+h-3)/2,c:(h-3-l)*l/2}
    M=Matrix(low).jacobian([f,j,n,o,c])
    assert M.det()!=0 and not M.det().free_symbols and M.free_symbols.isdisjoint(sub)
    assert all(expand(t.subs(sub))==0 for t in low)
    eq=[v.subs(sub) for p in rows for v in Poly(p,s).all_coeffs()]
    alternate(rows,sub)
    gb=groebner(eq,i,l,h,order='grevlex',domain=QQ)
    target=[l*l+3*l+(9-5*h)/4,(h-1)*l,h*h-14*h/5+Rational(9,5),i-l]
    assert len(gb)==4 and all(expand(x-y)==0 for x,y in zip(gb,target))
    T=H*(A*I*O-B*L*N)+A*B*G*O*F-I*N*V*F
    p=coeff(T,5).subs(sub).subs({h:1,l:i})
    g=i*i+3*i+1
    assert rem(p,g,i)==-4*i-1 and g.subs(i,-Rational(1,4))==Rational(5,16)
    assert gcd(p,g)==1
    # Adjoin the nonzero-slope constraint and the coefficient from (49).
    inv=symbols('inv')
    full=eq+[l*inv-1,coeff(T,5).subs(sub)]
    assert list(groebner(full,inv,i,l,h,order='lex',domain=QQ))==[1]
    print('With l invertible and the degree-five coefficient of (49), the ideal contains 1.')
    print('Section 6: five substitutions, four basis elements and degree-five remainder checked.')
    print('The final remainder is -4i-1. At its only zero the quadratic takes value 5/16.')

if __name__=='__main__':
    compare()
    rescale_check()
    scaled()
