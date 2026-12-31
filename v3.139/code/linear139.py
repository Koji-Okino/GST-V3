"""Linear constraints from both quotient coefficients and the endpoint factors."""
import limit
from flint import fmpz_mpoly_ctx


def linear():
    (u,v,x,p,y,q,r,h,e,a,b,s,t,cp,cq,f0,f1) = fmpz_mpoly_ctx.get(
        ("u","v","x","p","y","q","r","h","e","a","b","s","t","cp","cq","f0","f1")).gens()
    # e is ell/2; t is tau; f0*s and f1*t are values of F.
    A,B = r*u*p,1-r*v*q
    I,L = r*(q-x)-1,r*(y-p)-1
    N,O = (A-1)*t+r*u*x*s-1,r*v*y*t-B*s-1
    F = f1*t-f0*s-1
    J = v*t*(2+cp)+u*f0*s-1
    H = -v*f1*t-u*s*cq-1
    assert r**2*e*a*f0*s-2*h*(-A)*(r*x)*B*s == r**2*s*(e*a*f0+2*h*u*p*x*B)
    assert r**2*e*b*f1*t-2*h*(1-A)*(r*q)*(r*v*y)*t == r**2*t*(e*b*f1-2*h*(1-A)*q*v*y)
    assert N-O == (r*u*x+B)*s+(A-1-r*v*y)*t
    assert J+L+F-A-1-2*O-cp == ((u-1)*f0+2*B)*s+(v*(2+cp-2*r*y)+f1)*t-(cp-L+A+1)
    assert H+I+F-B-2*N+2-cq == (-u*(cq+2*r*x)-f0)*s+((1-v)*f1+2*(1-A))*t-(cq-I+B-2)
    print("Both endpoint factors, the slope difference and the two linear relations verified.")


def square():
    A,B,s,t = fmpz_mpoly_ctx.get(("A","B","s","t")).gens()
    D = A*s+B*t
    m,n = s*s,t*t
    assert (D**2-A**2*m-B**2*n)**2 == 4*A**2*B**2*m*n
    print("The square elimination identity verified.")


if __name__ == "__main__":
    linear()
    square()
