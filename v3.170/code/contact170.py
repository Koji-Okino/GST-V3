"""Symbolic checks for Sections 1-2 and exact arithmetic controls for Section 5."""
import limit
import sympy as s
from itertools import combinations
from math import prod

n,A,b=s.symbols('n A b')
E=10*n-6*A-4*b
g=7*n-3*(A+b)
assert s.expand(3*A+2*b+E-4*n-n-E/2)==0
assert s.expand(2*n+E/2-(A+b)-g+A)==0
assert s.expand((3*A+b+2*E-3*n-6)-(g+E-6))==0
assert s.solve([g-2,b-2*n],(n,b))=={n:3*A+2,b:6*A+4}
labels=set(range(5))
edges=list(combinations(labels,2))
for k in (1,2):
    for S in combinations(labels,k):
        shared=[e for e in edges if len(set(e)&set(S))!=1]
        assert len(shared)==(6 if k==1 else 4)
        for i in labels:
            assert (4-k)-sum(i in e for e in shared)>=(i in S)
        if k==1:
            for e in edges:
                # 6q evaluated on the singleton indicator.
                assert 4-3*sum(S[0] in t and not set(t)&set(e) for t in edges)==(4 if S[0] in e else -2)
print("Incidence degrees and local factor counts for all 15 splits verified.")

x,y,z=s.symbols("x y z")
v=s.Matrix([x,y,z])
X=v.applyfunc(lambda q:q*(q-1))
Y=v.applyfunc(lambda q:q*q*(q-1))
theta=s.Matrix([1/(q*(q-1)*prod(q-u for u in v if u!=q)) for q in v])
bracket=Y.jacobian(v)*X-X.jacobian(v)*Y
assert bracket==X.applyfunc(lambda q:q*q) or all(s.expand(a-b*b)==0 for a,b in zip(bracket,X))
assert s.cancel(theta.dot(X))==s.cancel(theta.dot(Y))==0
assert s.cancel(theta.dot(bracket))==1
dtheta=theta.jacobian(v).T-theta.jacobian(v)
assert s.factor(s.together(X.dot(dtheta*Y)))==-1
print("Contact form annihilates X and Y, evaluates to one on the bracket.")

a=s.symbols('a:5')
r=s.symbols('r:4')
res=[2*i-j-4*sum(a)-2 for i,j in zip(a,(*r,8-sum(r)))]
assert s.expand(sum(res)+18*(sum(a)+1))==0
print("Total residue -18(A+1) verified.")

# A binary monomial x^j y^(9-j) is stored by index j, including j=0 or 9.
for w in range(10):
    exps=[0,9-w,(9-w)//2]
    mat=s.zeros(18,27)
    for i,j in enumerate(exps):
        for k in range(9):
            mat[j+k,9*i+k]=1
    assert mat.rank()==18-w
# An example with nilpotents and a nonintegral K-rational coordinate.
z0=s.Rational(7,13)
for m in (1,2,5):
    M=s.eye(m)*z0
    for i in range(1,m):
        M[i,i-1]=1
    assert (M-z0*s.eye(m))**m==s.zeros(m) and M.trace()/m==z0
print("Rank controls for w = 0..9 and trace controls in lengths 1, 2 and 5 verified.")
