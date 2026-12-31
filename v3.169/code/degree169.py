"""Integer patterns, signed singleton data and the dimension bounds in degree 32."""
import limit
from itertools import combinations, permutations, product
from collections import Counter

V = (1,2,3,4,5)
pairs = list(combinations(V,2))
graphs = {"I":[12,13,14,15],"II":[12]*4,"III":[12,12,13,13],"IV":[12,12,34,34]}
def code(p):
    return tuple(sorted(p))
def obstruction(a,w):
    for p in permutations(V):
        A = [a[j] for j in p]
        if A[0]!=2 or A[3:]!=[2,2]:
            continue
        q = lambda i,j:w[code((p[i-1],p[j-1]))]
        if q(4,5)==4 and q(1,4)==q(1,5)==q(2,5)==5:
            return ''.join(map(str,p))
    return '-'

def count(A,name):
    G=[divmod(z,10) for z in graphs[name]]
    group=[p for p in permutations(V) if sorted(code((p[i-1],p[j-1])) for i,j in G)==G]
    r={i:sum(i in e for e in G) for i in V}
    tests=[Counter() for _ in range(4)]
    for cuts in combinations(range(1,A),4):
        a=dict(enumerate((y-x for x,y in zip((0,)+cuts,cuts+(A,))),1))
        jx={(i,j):r[i]+r[j]-G.count((i,j)) for i,j in pairs}
        assert all(k%2==0 for k in jx.values())
        w={(i,j):A-1-a[i]-a[j]+jx[i,j]//2 for i,j in pairs}
        assert sum(w.values())==6*A+4
        if any(w[p]<max(2,G.count(p)) for p in pairs):
            continue
        ok=[z for z in product(*(range(v+1) for v in a.values()))
            if all(2*max(z[i-1]+z[j-1],a[i]+a[j]-z[i-1]-z[j-1])<=w[i,j] for i,j in pairs)]
        if not ok:continue
        rep=min(''.join(str(a[j]) for j in p) for p in group)
        tests[0][rep]+=1
        if any(3*G.count((i,j))>a[i]+a[j]+r[i]+r[j]-2 for i,j in pairs):continue
        tests[1][rep]+=1
        for i in V:
            if r[i]!=4: continue
            J=set(V)-{i}
            if (A+a[i])%2 or not any(w[p]%2==w[code(J-set(p))]%2==0
                    for p in pairs if set(p)<=J):
                break
        else:
            tests[2][rep]+=1
            if A==10:
                assert rep=="22222" and name in ("I","III","IV")
                assert all(w[j,5]<=6 and 2*w[j,5]<A+a[j]+a[5] for j in [2,3,4])
                assert 4+2*w[4,5]+1-8-3=={"I":6,"III":4,"IV":6}[name]
            perm=obstruction(a,w)
            if perm=='-':tests[3][rep]+=1
            if rep==''.join(map(str,a.values())):
                print(3*A+2,name,rep,'w',*w.values(),'sign choices',len(ok),'relabel',perm)
    stats=[(sum(t.values()),len(t)) for t in tests]
    print(3*A+2,name,stats)
    return stats,tests[-1]

for A,expected in [(8,[(30,9),(17,5),(10,2),(0,0)]),
                   (9,[(20,9),(11,6),(2,2),(1,1)]),(10,[(20,9),(11,6),(3,3),(3,3)])]:
    tab=[count(A,name) for name in graphs]
    total=[tuple(map(sum,zip(*col))) for col in zip(*(u for u,v in tab))]
    print('Totals',3*A+2,total)
    if expected:assert total==expected
    if A==9:assert tab[3][1]=={'22221':1}
