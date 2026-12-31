"""First order system and finite degree tests. Zero-based indices."""
import limit
import contextlib,io,itertools as it
from collections import Counter
import sympy as s
with contextlib.redirect_stdout(io.StringIO()):
    import gap166 as g
u,b,z,r=s.symbols("u b z r")
L=u-2*b
M=(1-z)*(L+3*z*u)
assert not s.expand(6*z*(z-1)*(u*z-b)-L*z**2+2*M*z-M+L)
a1,b1,c1=s.symbols("A B C")
mat=s.Matrix([[-2*a1-b1,b1-c1],[b1-a1,-b1-2*c1]])+3*r*s.eye(2)
v=mat*s.Matrix([z,1])
assert not s.expand(v[0]-z*v[1]-(a1-b1)*z**2+2*(a1-c1)*z-b1+c1)
for S in [(i,) for i in range(5)]+list(g.pairs):
    I,J,K=[int(j in S) for j in range(3)]
    ed=int(len(S)==2 and I+J+K==2)
    H=mat.subs({a1:I,b1:J,c1:K,r:ed})
    assert H*s.Matrix([K-J,I-J])==s.zeros(2,1)
    if not (I or J or K): assert H==s.zeros(2)
    if len(S)==2 and I+J+K:
        assert H.trace() in (-2,2)
print("Riccati identity, matrix action and all singleton and residual directions verified.")
# Equations (13), (16), (17), (24) by exact polynomial expansion.
j,k,l,m,lin,quad = s.symbols("j k l m lin quad")
assert not s.expand((j-k)*(l-m)-(j-l)*(k-m)+(j-m)*(k-l))

def rate(v,w):
    return lin+quad*(v+w)+u*(v**2+v*w+w**2)

assert not s.expand(rate(j,k)+rate(l,m)-rate(j,l)-rate(k,m)-u*(j-m)*(k-l))
a0,b0,da,db = s.symbols("a0 b0 da db")
C = 2*a0*b0
D = a0**2-b0**2
E = a0**2+b0**2
assert not s.expand(C**2+D**2-E**2)

def diff(t):
    return t.diff(a0)*da+t.diff(b0)*db

assert not s.expand(diff(C)*D-C*diff(D)+2*E*(da*b0-a0*db))
M0 = 2*b-u
L0 = z*M0+3*u*z*(1-z)
assert not s.expand((1-2*z)*L0+z*(2-z)*M0-6*z*(z-1)*(u*z-b))
print("Matching identity, cross ratio, Wronskian and local Riccati equation verified.")
# Bound (9) for every multiset of four edges, even before the parity test.
triples = list(it.combinations(g.V, 3))
assert all(sum(i in T for T in triples)==6 for i in g.V)
sums = Counter(sum(max(1, sum(bool(set(e).intersection(T)) for e in G)) for T in triples)
               for G in it.combinations_with_replacement(g.pairs, 4))
assert sums == {36:705, 37:10}
print("Triple incidence sums in (9): 705 multisets give 36 and 10 give 37.")
for n in (23,26):
    A=(n-2)//3
    counts=[]
    print("n =",n)
    for tag,G in zip(["I","II","III","IV"],g.cases):
        aut=[p for p in it.permutations(g.V)
             if sorted(tuple(sorted((p[i],p[j]))) for i,j in G)==sorted(G)]
        r=[sum(i in e for e in G) for i in g.V]
        base=[a for a,w in g.admissible(A,G) if min(a)]
        keep=[a for a in base if all(a[i]+a[j]+r[i]+r[j]-2>=3*G.count((i,j))
                                      for i,j in g.pairs)]
        def reps(rows):
            return sorted({min(tuple(v[i]for i in p) for p in aut) for v in rows})
        counts.append((len(base),len(reps(base)),len(keep),len(reps(keep))))
        print(tag,*counts[-1],["".join(map(str,a)) for a in reps(keep)])
        expected={
            23:{"21112":-1,"31111":0 if tag=="I" else 1,"12211":3,"21211":-1},
            26:{"11222":-1,"21122":1,"12212":-1,"21212":2,"22211":0}
        }
        passed=set()
        nr=0
        for a in keep:
            for i in g.V:
                if r[i]!=4:
                    continue
                outside=[j for j in g.V if j!=i]
                w={(j,k):A-1-a[j]-a[k]+(r[j]+r[k])//2
                   for j,k in it.combinations(outside,2)}
                j,k,l,m=outside
                match=[(w[j,k],w[l,m]),(w[j,l],w[k,m]),(w[j,m],w[k,l])]
                assert all(x+y==A+a[i] for x,y in match)
                candidates=[k for k,(X,Y) in enumerate(match) if X%2==Y%2==0]
                word="".join(map(str,min(tuple(a[x] for x in z) for z in aut)))
                assert (-1 if (A+a[i])%2 else len(candidates))==expected[n][word]
                if n==26 and a==tuple(map(int,word)) and candidates:
                    assert candidates==([0] if tag=="I" else [0,1])
                if (A+a[i])%2 or not candidates:
                    break
            else:
                passed.add(min(tuple(a[j] for j in z) for z in aut))
                nr+=1
        print("After conic",tag,nr,sorted(passed))
        assert nr == {23:[0,0,2,0], 26:[6,0,4,0]}[n][len(counts)-1]
        if n == 26 and passed:
            a, = passed
            T = (1,2,3) if tag == "I" else (1,3,4)
            incidence = sum(bool(set(edge) & set(T)) for edge in G)
            bound = 2*sum(a[i] for i in T)+max(1,incidence)-6
            assert bound == {"I":5, "III":4}[tag]
            print("Degree 26, row", tag, "dimension at most", bound)
        for a in base:
            values=[]
            for T in it.combinations(g.V,3):
                e=sum(bool(set(edge)&set(T)) for edge in G)
                values.append(2*sum(a[i] for i in T)+max(1,e)-6)
            assert 10*sum(values) <= len(values)*(12*A-23)
    if n==23:
        assert counts==[(5,2,5,2),(3,2,0,0),(4,3,4,3),(4,1,0,0)]
    else:
        assert counts==[(10,2,10,2),(3,1,0,0),(7,3,7,3),(10,3,0,0)]
