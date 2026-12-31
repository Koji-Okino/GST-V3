"""Three local contradictions. Check the reduced algebra over the rationals."""
import limit
from sympy import symbols, Poly, groebner, Matrix, Rational, solve, expand

s,c,f,h,i,D,o,n,l,u,v,m=symbols('s c f h i D o n l u v m')
I=s*s+i*s+D
J=u*s+v
N=n-s
L=l-c*s
O=o-c*s
polys=[-h*N-s*J*O+u*I*L,J*L+f-u*s*O,J*L-f+c*u*I]
eq=[g for p in polys for g in Poly(p,s).all_coeffs() if g]
# br=o/l=-n/D and I0 F0 V0 = -2 B0 L0 H0
eq.extend([D*o+n*l,-c*D*f-2*l*h,m*D*l*c*h*f*u-1])
basis=groebner(eq,m,n,o,i,v,D,f,h,l,c,u,order='grevlex')
assert list(basis)==[1]
print('Single pole, saturated ideal',list(basis))
al,e,H,lo,io,fo,no,qo=symbols('alpha e H lo io fo no qo')
ans=solve([lo-H-e/2,io-2*lo+e+2*al,io+fo-e-lo-H,
           al+fo-io+3*e,no-io+3*e/2,qo-H-3*e/2],[H,lo,io,fo,no,qo],dict=True)[0]
assert ans[H]==5*al/2+9*e/4 and ans[fo]==2*al+3*e/2
print('Triple pole, ordinary orders',*[str(r)+'='+str(ans[r]) for r in (H,lo,io,fo,no,qo)])
for term in [io,H,no+qo,qo,no]:
    gap=expand(ans.get(term,term.subs(ans))-ans[fo])
    assert gap.coeff(al)>0 and gap.coeff(e)>0
    print('Lower bound on excess order',term,gap)
a,b=symbols('a b')
vec=[o-1,i+b,l+a,i-b-2,l-a-2*o]
sol=solve(vec,[o,i,l,a,b],dict=True)
assert sol==[{o:1,i:1,l:1,a:-1,b:-1}]
assert (i+2*b-2+2*o).subs(sol[0])==-1
print('Six poles, leading ratios',sol,'W/n = -1')
