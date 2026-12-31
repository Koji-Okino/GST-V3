"""Check (15)-(16) at the original O-root, without fixing a realization."""
import limit
import sympy as s

def verify():
    z,k,a,b,X,Y,P,Q,Ns,E,U=s.symbols("z k alpha beta X_s Y_s P Q N_s E Delta")
    h0,h1,j0,j1,f0,f1=s.symbols("h_0 h_1 j_0 j_1 f_0 f_1")
    # The coordinate t is still in the original chart.
    t=-k/z
    r=1-t
    D=k+z
    d=1+k+z
    A,B=1/(a*z),1/(b*z)
    n=A*Ns
    N=(t-1-1/z)**2
    W=a*b*E/(z*U)
    def val(left,right):
        return (t-1)*(t-left)+t*right
    I,L=val(B*X,B*Q),val(A*P,A*Y)
    scale=E/(z*U)
    H,J,F=[val(scale*u,scale*v) for u,v in [(h0,h1),(j0,j1),(f0,f1)]]
    # In (15) the reflected I,L,H,J,F correspond to L,I,J,H,F here.
    Ic,Lc=a*D*k+D*P-k*Y,b*D*k+D*X-k*Q
    Hc,Jc,Fc=[D*k*U+E*(D*u-k*v) for u,v in [(j0,j1),(h0,h1),(f0,f1)]]
    pairs=[(Ic,a*z**2*L),(Lc,b*z**2*I),(Hc,z**2*U*J),
           (Jc,z**2*U*H),(Fc,z**2*U*F)]
    # The three unscaled residuals use the original polynomials at t.
    pairs.extend([
        (Ic*Hc-(1-k*a)*D*Fc,a*z**4*U*(L*J-(A+t)*r*F)),
        (D*d**2*Jc-E*Ic*Lc,z**5*U*(r*N*H-W*I*L)),
        (D*d**2*(Ns-a*D)*Fc-E*(1+b*D)*Ic**2,
         a*z**6*U*(r*N*(n-r)*F-W*(r+B)*L**2))])
    for i,(left,right) in enumerate(pairs,1):
        if s.cancel(left-right)!=0:
            raise ArithmeticError(f"Reflected identity {i} failed")
    print("Reflected mark in original coordinates: 5 values and 3 residuals verified.")

if __name__=="__main__":
    verify()
