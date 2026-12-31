"""The six cases of (10), the polynomial relations and factorizations in Sections 3-7."""
from profiles88 import combinations_with_replacement, product
import sympy as s
from itertools import permutations, combinations

# Bounds of Section 3. For 2222 the matchings may be sorted arbitrarily.
cases=set()
for i,j,k,l in combinations_with_replacement((0,2,3),4):
    p=i+j+k+l
    for m in product(*(range(max(0,10-p),9-x) for x in (k+l,j+l,max(i+l,j+k)))):
        if sum(m)!=18-p: continue
        if i==l: m=tuple(sorted(m))
        cases.add((''.join(map(str,(i,j,k,l))),''.join(map(str,m)),
                   ''.join(str(p+r-10) for r in m)))
assert cases=={('0222','444','000'),('2222','244','022'),('2222','334','112'),
               ('2223','333','222'),('2233','233','233'),('3333','222','444')}
print('Incident degrees, matching degrees and quotient degrees:',sorted(cases))
a,b,c,d,v,e,f,r,x,y,z,w,H=s.symbols('a b c d v e f r x y z w H')
M=s.Matrix([[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]]) 
P=[w]+list(M*s.Matrix([0,x,y,z]))
m=sum(P)/5
T=lambda i:sum((p-m)**i for p in P)
phi=(30*T(4)-7*T(2)**2)/8
S=x*x+y*y+z*z
assert s.expand(phi-(w*w-S)**2-60*(x*x*y*y+x*x*z*z+y*y*z*z)+72*w*x*y*z)==0
for i in range(1,5):
 A=P[1:i]+P[i+1:]
 K=5*(w-P[i])**2/4+3*(w+P[i]-2*sum(A)/3)**2/4-2*sum((a-b)**2 for a in A for b in A)/6
 assert s.expand(K-2*(w*w-S)-12*(M*s.Matrix([0,y*z,x*z,x*y]))[i-1])==0
def eq(h):
 A,B,C,D=M*s.Matrix(h)/4
 J=A*A+2*A+s.Rational(5,3)*(B*B+C*C+D*D)
 return J*J-24*(1+A)*B*C*D-4*(B*B*C*C+B*B*D*D+C*C*D*D)
h=M*s.Matrix([(w*w-S-H)/H,6*y*z/H,6*x*z/H,6*x*y/H])
assert s.rem(s.cancel(eq(h)*H**4),H**2-phi,H)==0
F=s.expand(eq((a,b,c,d)))
A=s.expand(F.subs({a:0,b:1/b,c:1/c,d:1/d})*(b*c*d)**2)
X,Y,Z=3*b+2,3*c+2,3*d+2
T=(X*Y+Y*Z+Z*X)/6
assert s.expand(9*A-(T*(T+2)-X*Y*Z))==0
B=s.expand(F.subs({t:r/t for t in [a,b,c,d]})*(a*b*c*d)**2/r**2)
L=list(M*s.Matrix([v,0,e,f]))
A=s.expand(9*B.subs(dict(zip([a,b,c,d],L))))
T=e**2+f**2
assert s.expand(A-((r*(3*v*v+5*T)+6*v*(v*v-T))**2 -36*e*e*f*f*r*(r-12*v)))==0
print('Central quartic, four K forms, relation (13), cubic (15) and square identity (26) verified.')
Kvec=s.Matrix([2*(w*w-S)]*4)+12*M*s.Matrix([0,y*z,x*z,x*y])
for j in (1,2,3):
    others=[h for h in (1,2,3) if h!=j]
    assert s.expand((M*Kvec)[j]-3*s.prod((M*s.Matrix(P[1:]))[i] for i in others))==0
p=s.symbols('p2:6')
q=s.symbols('r2:6')
def minor(i,j):return q[i]*p[j]-q[j]*p[i]
for i,j,k,l in permutations(range(4)):
    assert s.expand(minor(i,j)*minor(k,l)-minor(i,k)*minor(j,l)+minor(i,l)*minor(j,k))==0
    assert s.expand(q[i]*minor(j,k)-q[j]*minor(i,k)+q[k]*minor(i,j))==0
def signed(vals,mode):
    return sum(M[mode,i]*s.prod(vals[j] for j in range(4) if j!=i) for i in range(4))
assert s.expand(signed(L,1)-8*v*e*f)==0
assert s.expand(signed(p,2)+(p[0]-p[3])*p[1]*p[2]-(p[1]-p[2])*p[0]*p[3])==0
print('Three products (9), all 24 permutations of (18),(19), and (22),(25) verified.')
