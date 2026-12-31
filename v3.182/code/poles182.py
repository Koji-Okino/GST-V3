"""Exact coefficient certificate for the shifted pole polynomial."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import argparse
import sympy as s

out=Path(__file__).resolve().parents[1]/"results"/"positive182.tsv"
parser=argparse.ArgumentParser()
parser.add_argument('--write',action='store_true')
args=parser.parse_args()
t,h,p,w,x,y,z=s.symbols('t h p w x y z',real=True)
P=(t-2*z)**3*(t+3*z)**2
assert s.expand(P)==t**5-15*z**2*t**3+10*z**3*t**2+60*z**4*t-72*z**5
R,S=P.subs(z,1+s.I*h).expand().as_real_imag()
I=s.cancel(S/h).subs(h**2,p)
R=R.subs(h**2,p)
assert not (I.has(h) or R.has(h))
assert s.expand(R.subs(t,2))==-240*p**2
assert s.expand(I.subs(t,2))==200*p-72*p**2
assert s.expand(I.subs(t,0))==-72*(p**2-10*p+5)
assert s.expand(R.subs(t,4))==392-240*p-120*p**2
print("Projection identities at 0, 2 and 4 verified.")
D=(R*R.subs(t,4*w)+p*I*I.subs(t,4*w)).subs(t,t-w)
A,B,C,E,G,H=s.Poly(D,t).all_coeffs()
assert A==s.expand(R.subs(t,4*w))
delta=(B*C-A*E)*(E*G-C*H)-(B*G-A*H)**2
F=s.Poly(delta,w,p).exquo(s.Poly(8192*((2*w-1)**2+p)**6*A,w,p))
J=s.Poly(F.as_expr().subs({w:1+x,p:9+y}),x,y,domain=s.ZZ)
support=sorted(J.terms())
assert len(support)==56 and all(c>0 for _,c in support)
assert {ij for ij,c in support}=={(i,j) for i in range(14) for j in range(7) if i+2*j<=13}
assert J.nth(0,0)==202214745000 and sum(J.coeffs())==4296583719512
print("Exact division in Z[w,p]. All 56 coefficients with i+2j <= 13 positive.")
print("Constant and sum:",J.nth(0,0),sum(J.coeffs()))
data="i\tj\tcoefficient\n"+''.join(f"{i}\t{j}\t{c}\n" for (i,j),c in support)
if args.write:
    out.write_bytes(data.encode('ascii'))
assert out.read_bytes()==data.encode('ascii')

# Besides the weighted degree bound, check the signs of all grid divisors.
# The first column w=1 is negative. For w>=2, p>=9 the shifted
# polynomial has positive coefficients and a positive constant term.
off = s.Poly(A.subs({w:x+2,p:y+9}),x,y,domain=s.ZZ)
assert off.nth(0,0)==68256 and len(off.terms())==12 and min(off.coeffs())>0
edge = s.Poly(A.subs({w:1,p:y+9}),y,domain=s.ZZ)
assert edge.nth(0)==-11488 and max(edge.all_coeffs())<0
full = s.Poly(delta,w,p)
assert full.degree(w)==30 and full.degree(p)==14
assert max(i+2*j for (i,j),c in full.terms())==30
print("Grid a5: 16 negative, 480 positive. Delta degrees: 30 and 14.")
