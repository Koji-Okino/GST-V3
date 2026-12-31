from complete import *
from sympy import expand
if not __debug__: raise RuntimeError("Enable assertions")
splits=[{v} for v in V]+[set(e) for e in E]
for s in splits:
    internal=lambda e: int(len(s.intersection(e))!=1)
    assert min(map(internal,E))==0
    assert min(sum(internal(e) for e in combinations(t,2)) for t in combinations(V,3))==1
for e in E:
    assert sum((2 if len(s)==1 else 6) for s in splits if len(s.intersection(e))!=1)==30
print("15 split valuations, 10 edge degrees: PASS")
u=symbols("u1:6"); v=symbols("v1:6")
P=lambda i,j:u[i]*v[j]-v[i]*u[j]
for i,j,k,l in combinations(range(5),4):
    assert expand(P(i,j)*P(k,l)-P(i,k)*P(j,l)+P(i,l)*P(j,k))==0
r,s,t,w=symbols("r s t w")
h=lambda i:r*u[i]+s*v[i]
g=lambda i:t*u[i]+w*v[i]
for i,j,k in combinations(range(5),3):
    assert expand(P(i,j)*h(k)-P(i,k)*h(j)+P(j,k)*h(i))==0
for i,j in combinations(range(5),2):
    assert expand(h(i)*g(j)-h(j)*g(i)-(r*w-s*t)*P(i,j))==0
assert 2*26-12==40<60
print("5 minor identities, 10 additive relations, 10 proportional minors: PASS")
# A negative end-to-end case with ten pairwise coprime sextics.
b={e:pol((x+i)**6) for i,e in enumerate(E,1)}
assert complete(b)==("constants",None)
print("Negative sextic input rejected at constant test: PASS")
# Synthetic modular data. P_1i = P_2i modulo x^6, no full Pluecker claim.
b[1,2]=pol(x**6)
for k in K:
    b[1,k]=pol((x+k)**6)
    b[2,k]=b[1,k]+pol(k*x**6)
assert coprime(b.values())
c={e:1 for e in E}
M=matrix(b,c); H=matrix(b,c,True)
assert M.shape==(42,6) and H.shape==(54,6)
assert M.rank()==H.rank()==6
for k,A,B,C in blocks(b,c):
    B1=prod(b[1,j] for j in range(2,6))
    B2=b[1,2]*prod(b[2,j] for j in K)
    div=b[1,2]*b[1,k]*b[2,k]
    assert A*div==-b[2,k]**2*B1 and B*div==b[1,k]**2*B2
    assert (b[1,k]**2*b[2,3]**2-b[2,k]**2*b[1,3]**2).rem(b[1,2]).is_zero
    L=b[1,2]*C
    # An input equal modulo b12 has equal N residues of zero there.
    assert (A+B).rem(b[1,2]).is_zero
    assert L.degree()==18
print("Synthetic residue test including a repeated divisor: 42x6 and 54x6, rank 6")
# Positive unit test of the constant solver on lower-degree data:
# a rational Pythagorean parametrization supplies squares for one relation.
p=pol(x**2-1); q=pol(2*x); z=pol(x**2+1)
assert p**2+q**2==z**2
A=Matrix.hstack(vec(p**2,25),vec(-z**2,25))
assert A.gauss_jordan_solve(vec(-q**2,25))[0]==Matrix([1,1])
print("Single quartet coefficient recovery: PASS")
for d in (2,3,6):
    U=pol(x**d+1); W=pol(x); V0=pol(1)
    n=18//d
    cols=([U**i*V0**(n+1-i) for i in range(n+2)]+[W*U**i*V0**(n-i) for i in range(n+1)]
          if d==2 else [pol(x**j)*U**i*V0**(n-i) for i in range(n+1) for j in range(3)])
    assert Matrix.hstack(*(vec(p,21) for p in cols)).rank()==len(cols)
    print("Example separation, degree",d,"independent columns",len(cols))

# Isolate the b12 component before imposing the C_k conditions.
def pivot_residues(constants):
    L=b[1,2]
    return [Matrix.hstack(*(vec((f*pol(x**i)).rem(L),6)
                            for f in (A,B) for i in range(3)))
            for k,A,B,C in blocks(b,constants)]
R=pivot_residues(c)
J=Matrix.vstack(*R)
D=Matrix.vstack(Matrix.eye(3),Matrix.eye(3))
assert R[0].rank()==J.rank()==3 and J*D==Matrix.zeros(18,3)
assert Matrix.vstack(M,J[6:,:]).rank()==M.rank()
print("Modulo x^6 alone: first block rank 3, stacked rank 3, diagonal kernel dimension 3")
bad=c.copy()
bad[2,4]=2
Q=pivot_residues(bad)
assert Q[0]==R[0] and Q[2]==R[2]
assert Matrix.vstack(*Q).rank()==6 and (Q[1]*D).rank()==3
print("Control changing only c24 to 2: first block rank 3, stacked rank 6")
