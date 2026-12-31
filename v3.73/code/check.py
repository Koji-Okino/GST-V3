from rank73 import *
from local72 import combine,least_degree,residues
from itertools import product,combinations
from sympy import symbols,expand
from collections import Counter
if not __debug__: raise RuntimeError("Enable assertions")
# Check formula (2) and all Pluecker multipliers as monomials.
b=dict(zip(E,symbols("b0:10")))
c=dict(zip(E,symbols("c0:10")))
Q=scaled(b,c)
B=prod(b.values())
Bi={i:prod(b[e] for e in E if i in e) for i in V}
for i,j in E:
    assert Q[i,j]*Bi[i]*Bi[j]==B*c[i,j]*b[i,j]**2
for i,j,k,l in combinations(V,4):
    for a,d in [((i,j),(k,l)),((i,k),(j,l)),((i,l),(j,k))]:
        assert Q[a]*Q[d]*Bi[i]*Bi[j]*Bi[k]*Bi[l]==B**2*c[a]*c[d]*b[a]**2*b[d]**2
print("Scaled entries 10/10 and three multipliers per quadruple 15/15")
# Generic two-row minors test all reconstruction signs over a fraction field.
y,z=symbols("y1:6"),symbols("z1:6")
M={(i,j):y[i-1]*z[j-1]-z[i-1]*y[j-1] for i in V for j in V}
for i,j in E:
    for k in set(V)-{i,j}:
        for row in (y,z):
            assert expand(M[i,j]*row[k-1]-M[i,k]*row[j-1]+M[j,k]*row[i-1])==0
print("Generic minor identities for both rows 60/60")
# Permitted third labels for each pivot and modulus, tested by support.
for p in E:
    i,j=p
    for e in edges(p):
        for k in set(V)-set(p):
            a,d=sorted((i,k)),sorted((j,k))
            permitted=(e==p or k in e)
            assert (e not in edges(tuple(a)))==permitted
            assert (e not in edges(tuple(d)))==permitted
print("Modulus support for all pivot, modulus and third-label choices 120/120")
# Direct matrix ranks, actual gcd degrees and CRT minimum on abstract inputs.
count=0
for mu in range(3):
    for hs in product(range(mu+1),repeat=4):
        h=sum(hs)
        if h>mu: continue
        v=pol(1+x**(mu-h))
        g=pol(prod((x-i)**n for i,n in enumerate(hs)))
        data=[]
        for i,n in enumerate(hs):
            L=pol((x-i)**6)
            R=(v+pol((x-i)**(6-n))).rem(L)
            assert R.gcd(L).degree()==0 and ((R-v)*g).rem(L).is_zero
            data.append((L,R))
        assert least_degree(*combine(data))==mu
        A=Matrix.vstack(*(block(*pair) for pair in data))
        assert A.rank()==3+mu
        rs=[hankel(L,R).rank() for L,R in data]
        assert rs==[block(L,R).rank()-3 for L,R in data]
        assert rs==[mu-h+n for n in hs] and 4*mu-sum(rs)==3*h
        assert g.gcd(g*v).degree()==h
        assert [g.gcd(L).degree() for L,R in data]==list(hs)
        count+=1
print("Abstract CRT distributions",count,"and local ranks",4*count)
def permutations(part):
    if len(part)==10:
        yield part
        return
    p=E[len(part)]
    for e in edges(p)[1:]:
        if e not in part.values():
            yield from permutations({**part,p:e})
perms=list(permutations({}))
assert sigma in perms
def counts(s):
    return Counter((e,p==e) for p in E for e in edges(p) if e!=s[p])
for s in perms:
    a=counts(s)
    assert all(a[e,True]==1 and a[e,False]==2 for e in E)
print("Disjoint permutations",len(perms),"with all 20 coefficients verified")
control=dict(sigma)
control[(1,2)]=(1,2)
assert counts(control)[(1,2),True]==0
print("Self-modulus control misses the pair contribution as predicted")
b={e:pol((x+i)**6) for i,e in enumerate(E,1)}
c={e:1 for e in E}
Q=scaled(b,c)
for p in E:
    for e in edges(p):
        L,R=residue(b,Q,p,e)
        assert R.gcd(L).degree()==0
assert [residue(b,Q,(1,2),e) for e in edges((1,2))]==list(residues(b,c))
assert decide(b)==("constants",None)
print("Synthetic units 40/40, pivot 12 matches v3.72, negative input rejected")
