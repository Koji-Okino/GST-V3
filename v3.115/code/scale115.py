"""Check the five normalization factors and the residue calculation over Q."""
import limit
from sympy import symbols, cancel, expand, factor, groebner, QQ
a,b,F,H,I,L,N,r=symbols('a b F H I L N rho',nonzero=True)
# Capital letters in this block are values at zero. a=A(0), b=B(0).
J=a*F/L
O=-b*L*N/(a*I)
lam=-H*N/(I*L)
Q=-H*I/N
W=a*a*I/(L*L)
V=-2*b*L*H/(I*F)
T=a*I*O/F
u=r*b*F/(H*I)
# Compare the coefficients of each product in order, including the signs.
assert all(cancel(z)==0 for z in [
    lam*I*L/(-H*N)-1, r*J*O/(H*N)+u, r*b*F/(H*I)-u, -N*Q/(H*I)-1,
    a*I*O/(F*T)-1,-b*L*N/(F*T)-1,
    -a*b*N/(J*T)-1,L*O*W/(J*T)-1,
    -r*a*b*O/(H*T)+u,I*N*V/(H*T)-2])
print('Five exact identities: ten normalization ratios checked.')
s,f,h,i,j,l,U=symbols('s f h i j l U')
F,H,I,J,L=[1+c*s for c in (f,h,i,j,l)]
rows=[2*F-I-L,2*J-1-L,2*H+U*s-2*I,H-U*s*J-I*L]
eq=[expand(g).coeff(s,1) for g in rows]+[expand(rows[-1]).coeff(s,2)]
assert eq==[2*f-i-l,2*j-l,2*h+U-2*i,h-U-i-l,-U*j-i*l]
sol={f:-U,h:-U,i:-U/2,j:-3*U/4,l:-3*U/2}
assert all(expand(z.subs(sol))==0 for z in eq)
out=expand(H*I+U*s*F).coeff(s,2)
assert expand(out.subs(sol))==-U**2/2
# Normalize the nonzero slope U to one by changing the variable s.
g=groebner([x.subs(U,1) for x in eq+[out]],f,h,i,j,l,domain=QQ)
assert list(g)==[1]
print('Slopes (f,h,i,j,l)/U = -1,-1,-1/2,-3/4,-3/2.')
print('Quadratic coefficient -U^2/2. At U=1 the Groebner basis is {1}.')
