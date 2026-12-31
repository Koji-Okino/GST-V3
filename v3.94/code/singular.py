"""Check the coefficient equations without dividing by delta, then the singular fibre."""
import limit
import sympy as s
z,x,A,B,U,V=s.symbols("z x A B U V")
u=U-1;v=V-1
h=z*z-1
du=(2*z-1)*U-z;dv=(2*z-1)*V-z
pu=(z+1)*u-(z-1)**2;pv=(z+1)*v-(z-1)**2
K=1+z*z*x;N=1+x;T=K*N
X=A*x+z*z*u*x*x;Y=v+B*x
H=T+X;I=T+Y
M=1+((z*z+3)/2+A*(2-1/V))*x+z*U*x*x
L=V+(1+z*z+B+h*V/2)*x+z**3*x*x
W=H*I+X*Y
def zero(f):
    assert s.cancel(f)==0
def c(f,i):
    return f.expand().coeff(x,i)
m0=2*z*c(M,1)-2*c(H,1)-h*U
zero(V*m0-2*dv*A+V*(z-1)*pu)
zero(2*c(W-L*M,3)/z+z*m0-2*du*B+U*(z-1)*pv)
for i in (0,1,4):zero(c(W-L*M,i))
print("Secant identities confirmed before dividing by either delta.")
# Force delta_v=0. The other case follows by coordinate reversal.
uv={V:z/(2*z-1),U:(z*z-z+2)/(z+1)}
zero(dv.subs(uv));zero(pu.subs(uv))
zero(du.subs(uv)-2*(z-1)*(z*z-z+1)/(z+1))
uv[B]=-(z-1)*(z*z-z+2)/(2*(2*z-1))
zero((2*du*B-U*(z-1)*pv).subs(uv))
zero(c(W-L*M,2).subs(uv)-(z-1)**2*(2*(z+1)*A+z*(z-1)**2)/(2*(2*z-1)))
uv[A]=-z*(z-1)**2/(2*(z+1))
zero((W-L*M).subs(uv))
def entries(f,lo):
    return [s.factor(c(f,i).subs(uv)) for i in range(lo,lo+4)]
Q=s.Matrix([entries(K*I*M-N*H*L,1),entries(M*M-N*N*(2*H-T),1),entries(L*L-K*K*(2*I-T),0)])
polys=[]
for cols in [(0,1,2),(0,1,3)]:
    num,den=s.factor(Q[:,list(cols)].det()).as_numer_denom()
    assert all(s.factor(i) in (z+1,2*z-1) for i,k in s.factor_list(den)[1])
    polys.append(num)
    print("Minor",cols,"=",s.factor(num/den))
assert s.factor(s.gcd(*polys))==z**2*(z-1)**8
print("Numerator gcd z^2 (z-1)^8. Singular fibres excluded.")
# The swapped linear coefficients in (14), after using (17).
cnew=(z*z+3)/2+B*(2-1/U)
enew=1+z*z+A+h*U/2
zero(z*c(M,1)-enew-m0/2)
zero(2*U*(z*cnew-c(L,1))-(2*du*B-U*(z-1)*pv))
y=1/(z*z*x)
h1,i1,m1,l1=[p.subs(x,y)*b*x**2 for p,b in [(I,z*z),(H,z*z),(L,z),(M,z**3)]]
def cubics(a,b,c,d):
    return [(K*b*c-N*a*d)/x,(c*c-N*N*(2*a-T))/x,d*d-K*K*(2*b-T)]
d0,f0,l0=cubics(H,I,M,L)
for f,g in zip(cubics(h1,i1,m1,l1),[-z**3*d0,z**2*l0,z**4*f0]):
    zero(f-x**3*g.subs(x,y))
print("All three scaled reversals and both coefficient swaps in (18) verified.")
