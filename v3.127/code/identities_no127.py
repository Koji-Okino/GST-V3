"""Polynomial and rational substitutions for NO. Does not call the interval search."""
import limit
import sympy as s

checks = 0

def same(f,g):
    global checks
    assert s.cancel(f-g)==0
    checks+=1

def equations():
    z,c,e,a,b,P,Q,X,Y,M,N,E,U = s.symbols("z c e a b P Q X Y M N E U")
    A, B, nu, omega = 1/(z*a), 1/(z*b), c/z, e/z
    C, D, d = c+z, e+z, c+e+z
    r, p, q = 1+nu, A*P, B*Q
    x, y, m, n = X*B, Y*A, M*B, N*A
    R,S = C**2/e**2, D**2/c**2
    # (15) and the scaled versions of (14).
    same(((Q+2)*B+2*E/z)/(1+B), (Q+2+2*E*b)/(1+z*b))
    same(((P+2)*A+2*E/z)/(1+A), (P+2+2*E*a)/(1+z*a))
    T=(Q+2+2*E*b)/(1+z*b)
    same((T-Q-2)/(2*E-z*T), b)
    same((1+B)*R*P/B, (1+z*b)*R*P)
    same((1+A)*S*Q/A, (1+z*a)*S*Q)
    same((q+2*B+2*E/z-x)/B, 2+2*E*b+Q-X)
    same((p+2*A+2*E/z-y)/A, 2+2*E*a+P-Y)
    same((x-q-1)**2/B**2-4*q/B**2, (X-Q-z*b)**2-4*Q*z*b)
    same((y-p-1)**2/A**2-4*p/A**2, (Y-P-z*a)**2-4*P*z*a)
    # Endpoint scalings.
    W=a*b*E/(z*U)
    H0=W*x*p/r**2
    H1=2*W*B**2*Q*(1+A)/((1+omega)**2*(m-1))
    J1=W*y*q/(1+omega)**2
    J0=2*W*A**2*P*(1+B)/(r**2*(n-1))
    same(H0*2*A*(1+B)/(x*(n-1)), J0)
    same(J1*2*B*(1+A)/(y*(m-1)), H1)
    same((a*b*H0/W).subs(X,(1+z*b)*R*P), (1+z*b)*P**2/e**2)
    same((a*b*J1/W).subs(Y,(1+z*a)*S*Q), (1+z*a)*Q**2/c**2)
    same(a*b*J0/W, 2*(1+z*b)*P/(C**2*(N-z*a)))
    same(a*b*H1/W, 2*(1+z*a)*Q/(D**2*(M-z*b)))
    H,J,F=s.symbols('H J F')
    u,v=s.symbols('u v')
    def monic(x,y):
        return r*(r-1)+(1-r)*x+r*y
    I,L=monic(x,q),monic(p,y)
    Ic=b*C*c+C*Q-c*X
    Lc=a*C*c+C*Y-c*P
    same(b*z**2*I,Ic)
    same(a*z**2*L,Lc)
    u0,v0=u*E/(z*U),v*E/(z*U)
    same(z**2*U*monic(u0,v0), C*c*U+E*(C*v-c*u))
    same(((v0-u0-1)**2-4*u0)*(z*U)**2/E, E*(u-v)**2-2*z*U*(u+v)+(z*U)**2/E)
    Hc,Jc,Fc=(z**2*U*v for v in (H,J,F))
    O=(r+omega)**2
    same(b*z**4*U*(I*H-(1+B-r)*r*F), Ic*Hc-(1-c*b)*C*Fc)
    same(z**5*U*(r*O*J-W*I*L), C*d**2*Jc-E*Ic*Lc)
    same(b*z**6*U*(r*O*(m-r)*F-W*(r+A)*I**2), C*d**2*(M-b*C)*Fc-E*(1+a*C)*Ic**2)
    print("NO rational identities checked:",checks)

if __name__ == "__main__":
    equations()
