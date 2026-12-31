"""Optional polynomial checks of the sign identities. Run with SymPy."""
from rebuild import ROOT
from itertools import combinations
import sympy as sp
if not __debug__: raise RuntimeError("Run without -O")
from check_logs import S
F=sp.symbols('F1:6')
p=lambda j:sum((f-sum(F)/5)**j for f in F)
phi=(30*p(4)-7*p(2)**2)/8
count=0
for e in S[5:]:
    i,j=e
    J=sorted(set(range(5))-set(e))
    K=(5*(F[i]-F[j])**2/4+3*(F[i]+F[j]-2*sum(F[a] for a in J)/3)**2/4
       -2*sum((F[a]-F[b])**2 for a,b in combinations(J,2))/3)
    G=K**2-4*phi
    grad=[sp.diff(G,z) for z in F]
    for split in S:
        val=dict(zip(F,[int(t in split) for t in range(5)]))
        expected=3 if split==e else 0 if len(split)==2 else 2 if split[0] in e else -1
        assert K.xreplace(val)==expected and phi.xreplace(val)==int(len(split)==1)
        if expected in (0,2):
            assert G.xreplace(val)==0 and all(g.xreplace(val)==0 for g in grad)
        count+=1
print('Quartic and K evaluations, with required gradient zeros:',count)
a,b,t,A,B,C,u,v,w,M=sp.symbols('a b t A B C u v w M')
Q=A*t*t+2*B*t+C
polar=A*a*b+B*(a+b)+C
assert sp.expand((a-b)*Q.diff(t).subs(t,a)/2-Q.subs(t,a)+polar)==0
assert sp.expand(Q.subs(t,a)*Q.subs(t,b)-polar**2-(A*C-B**2)*(a-b)**2)==0
contact=(u**2-M)/(u*(a-b))
lhs=(contact-(u-w)/(a-b))/(a-b)
rhs=(w-M/u)/(a-b)**2
assert sp.cancel(lhs-rhs)==0
assert sp.cancel(lhs.subs(w,v)-(v-M/u)/(a-b)**2)==0
assert sp.cancel(u*lhs.subs(w,-v/2)-(-u*v/2-M)/(a-b)**2)==0
assert sp.cancel(sp.apart(1/((t-a)*(t-b)),t)-1/((a-b)*(t-a))+1/((a-b)*(t-b)))==0
print('Polarization, determinant, contact and both signs in (21)-(22): verified')
x,y,z=sp.symbols('x y z')
assert sp.expand((a-b)*(x-y)-(a-x)*(b-y)+(a-y)*(b-x))==0
F1,F2,F3=t**2*x,y**2*z, -t**2*x-y**2*z
wr=lambda f,g:f.diff(t)*g-f*g.diff(t)
assert sp.expand(wr(F1,F2)-wr(F2,F3))==0
f,g,r,s=sp.symbols('f g r s')
# First jets at a simple root: P = f*t, next P = y+g*t, preceding P = v+w*t.
P=f*t
H=y+g*t
L=v+w*t
omega=sp.cancel(wr(P**2*(x+r*t),H**2*(z+s*t))/(P*H*L))
assert sp.cancel(omega.subs(t,0)-2*(P*H*L).diff(t).subs(t,0)*x*z/v**2)==0
print('Pluecker, cyclic Wronskian, simple-root formula (27): verified')
