"""Verify the residue equations, Wronskian cancellation and degree 23 counts."""
import limit
import contextlib
import io
import itertools as it
import sympy as s
with contextlib.redirect_stdout(io.StringIO()):
    from gap166 import admissible,cases
V=range(5)
pairs=list(it.combinations(V,2))
a=s.symbols('a:5')
A=sum(a)
r=list(s.symbols('r:4'))
r.append(8-sum(r))
mu=[2*a[i]-r[i]-4*A-2 for i in V]
for i,j in pairs:
    w2e=2*(A-1-a[i]-a[j])+r[i]+r[j]
    assert s.expand(w2e+mu[i]+mu[j]-sum(mu)/3)==0
    for S in [(i,) for i in V]+pairs:
        q=sum((int(k in S)-int(l in S))**2*(1-3*int(not {k,l}&{i,j})) for k,l in pairs)
        assert q==(6*int(S==(i,j)) if len(S)==2 else 6*int(S[0] in (i,j))-2)
for tri in it.combinations(V,3):
    for S in [(i,) for i in V]+pairs:
        count=sum(len(set(S)&set(edge))!=1 for edge in it.combinations(tri,2))
        assert count==1+2*int(set(S).isdisjoint(tri))
x,y,z,u,D,a0,alpha=s.symbols('x y z u D a0 alpha')
p,q,r=[D*u*X**2 for X in (x,y,z)]
b,c,d=[alpha*Y+2*Y**2/D+2*D*u*a0*X for X,Y in zip((x,y,z),(p,q,r))]
W=(p-q)*(b-d)-(p-r)*(b-c)+2*(p-q)*(p-r)*(q-r)/D
assert s.expand(W-2*D**2*u**2*a0*(x-y)*(x-z)*(y-z))==0
print("Quadrics 150, residue equations 10, forced multiplicities 150 and W identity OK.")
for G,expected in zip(cases,[(5,5,2),(3,3,2),(6,4,3),(4,4,1)]):
    rows=list(admissible(7,G))
    positive=[v for v,w in rows if min(v)>0]
    aut=[p for p in it.permutations(V) if sorted(tuple(sorted((p[i],p[j])))for i,j in G)==sorted(G)]
    reps=sorted({min(tuple(v[i]for i in p)for p in aut)for v in positive})
    assert (len(rows),len(positive),len(reps))==expected
    print('n=23',expected,'representatives',reps)
