"""Moving frames, leading terms and the two quartic tests in Sections 1 and 2."""
import limit
from itertools import combinations
import sympy as s

# Arbitrary first jets of u,c, a moving affine frame and dt/dtau.
a,b,c,u,L,N,r = s.symbols("a b c u L N r")
dc,du,dL,dN,dr = s.symbols("dc du dL dN dr")
y = s.Symbol("y")
def dt(f):
    return sum(s.diff(f,z)*v for z,v in zip((c,u,L,N,r),(dc,du,dL,dN,dr)))
def invariant(A,B,C,U):
    return 27*U**2*A-9*U*B*C+2*C**3+9*(U*r*dt(C)-C*r*dt(U))

x = (y-N)/L
A,B,C,U = reversed(s.Poly(r*(L*(a+b*x+c*x**2+u*x**3)+dL*x+dN),y).all_coeffs())
I = 27*u**2*a-9*u*b*c+2*c**3+9*(u*dc-c*du)
assert s.cancel(invariant(A,B,C,U)-r**3*I/L**3)==0
assert s.cancel(3*U*y+C-r*(3*u*x+c)/L)==0
assert s.cancel(U*L**2-r*u)==0
P = y*(y-1)*(2*y-1)
assert [(P.subs(y,i),P.diff(y).subs(y,i)) for i in (0,1)] == [(0,1),(0,1)]
delta = c/(3*u)+s.Rational(1,2)
assert s.cancel(I.subs({a:0,b:-c-u})-27*u**2*(dt(delta)-u*delta/2+2*u*delta**3))==0
assert 2*5**3+3*(-4)**3+2**3==66 and -9*3*1*(-4)+2*(-4)**3==-20
assert 10*66-33*20==0
print("Moving affine frame and source coordinate, interpolation, (4) and (9) verified.")

# Under E=0, (14) forces 0 <= g <= 5 and 0 <= A <= 60g/57
# in a putative exception. The residue equality would then force 11 | 8g.
possible=[]
for g in range(6):
    for singleton in range(max(0,g-1),60*g//57+1):
        n=3*singleton-2*g
        pairs=2*n-g
        if n>=3 and pairs>=0:
            assert n==singleton==pairs==g
            possible.append(g)
            assert all(12*pairs-4*singleton-11*w for w in range(singleton+1))
assert possible==[3,4,5]
print("E=0: all numerical cases left by (14) contradict the exact residue sum.")

# The quartic on the hyperplane of centered values, evaluated before centering.
f=s.symbols("f1:6")
p=tuple(v-sum(f)/5 for v in f)
M2=sum(v**2 for v in p)
quartic=30*sum(v**4 for v in p)-7*M2**2
pairs=list(combinations(range(5),2))
sq=lambda ij: (f[ij[0]]-f[ij[1]])**2
q={ij:(sum(map(sq,pairs))-3*sum(sq(kl) for kl in pairs if set(ij).isdisjoint(kl)))/6
   for ij in pairs}
def jet(F):
    return [F]+[s.diff(F,v) for v in f]
def at(forms,indices):
    data={v:int(i in indices) for i,v in enumerate(f)}
    return [F.xreplace(data) for F in forms]
Q=jet(quartic)
for ij in pairs:
    assert at(Q,ij)==[0]*6
    assert at(q.values(),ij)==[int(kl==ij) for kl in pairs]
for h in range(5):
    assert at(q.values(),[h])==[s.Rational(2 if h in ij else -1,3) for ij in pairs]
    for ij in pairs:
        if h in ij:
            assert at(jet(18*q[ij]**2-quartic),[h])==[0]*6
def moment(v):
    v=[i-s.Rational(sum(v),5) for i in v]
    return sum(i**4 for i in v)/sum(i**2 for i in v)**2
assert [moment(v) for v in ((1,0,0,0,0),(1,1,0,0,0),(0,0,0,1,-1),(0,1,1,-1,-1))]==[
    s.Rational(13,20),s.Rational(7,30),s.Rational(1,2),s.Rational(1,4)]
print("Quartic critical ratios, 10 pair jets and 20 incident singleton jets verified.")

# Check the local degree estimate after (20) and the graph argument on page 12.
d,n,A,b,i,j,cnt=s.symbols("d n A b i j cnt")
E=10*n-6*A-4*b
expr=n-d+2*(3*A+2*b-4*n)-2*(i+j)+cnt
assert s.expand(expr.subs(cnt,E)-(3*n-d-2*(i+j)))==0
assert [((3*N-D)//2) for N,D in [(3,6),(6,13),(14,31)]]==[1,2,5]

def forbidden(edges):
    # A four-cycle is a complete bipartite graph with parts of size two.
    # A triangle disjoint from an edge is the second forbidden subgraph.
    for ab in pairs:
        rest=set(range(5))-set(ab)
        if any(all(tuple(sorted((u,v))) in edges for u in ab for v in cd)
               for cd in combinations(rest,2)):
            return True
        if ab in edges and all(ij in edges for ij in combinations(sorted(rest),2)):
            return True
    return False

graphs=list(combinations(pairs,6))
assert len(graphs)==210 and all(forbidden(G) for G in graphs)
five=[G for h in range(5) for G in combinations([ij for ij in pairs if h not in ij],5)]
assert len(five)==30 and all(forbidden(G) for G in five)

# An incident pair is forced missing if the maximum allowed weight
# is smaller than the orders prescribed at either of its two sign values.
from itertools import combinations_with_replacement
def impossible(slots,cap):
    fixed={}
    for edge in pairs:
        incident=[eps for i,eps in slots if i in edge]
        need=2*max(incident.count(eps) for eps in (-1,1))
        if need<=cap-len(incident):
            continue
        values={eps*(2 if i in edge else -1) for i,eps in slots}
        if len(values)>1:
            return True
        value=values.pop()
        if any(v==value and set(F)&set(edge) for F,v in fixed.items()):
            return True
        fixed[edge]=value
    return False
for size,cap,count in [(1,2,10),(3,5,220)]:
    options=list(combinations_with_replacement([(i,e) for i in range(5) for e in (-1,1)],size))
    assert len(options)==count and all(impossible(z,cap) for z in options)
print("Direct exclusions: 210 + 30 labelled graphs and 10 + 220 signed multisets verified.")
