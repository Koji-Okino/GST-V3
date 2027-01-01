"""Second calculations for v3.205 using Newton sums and residue minima.

The arithmetic implementation uses the same cyclic-word characterization
as stable205. The reflection check reads vectors from the separately
regenerated study transcripts. Neither test requires a flatness assumption.
"""
from pathlib import Path
from runpy import run_path
from math import comb, gcd
from collections import Counter, defaultdict
from fractions import Fraction as F
from heapq import heappop, heappush
from functools import cache
BASE = Path(__file__).resolve().parents[1]
run_path(str(BASE/"code/limit.py"))
from flint import fmpz_poly, fmpz_mat


def check_char():
    for m in range(3,30):
        for z in (-2,-1,1,2,3):
            A = fmpz_mat([[z**j if i+j < m else 0 for j in range(m)] for i in range(m)])
            poly = A.charpoly()
            assert all(poly[m-r] == char(m,r)(z) for r in range(1,m+1))
    print("PASS 135 integer specializations of transfer matrices")


@cache
def char(m,r):
    """[t^r] det(I - t A), A_ij=[i+j<=m-1] z^j, 0<=i,j<m.
    A principal minor on s1<...<sr is nonzero iff the selected row lengths
    in reverse order equal 1,...,r. Then it is the antidiagonal permutation
    term. Pair small indices with complements of large indices relative
    to m-1. This gives u disjoint ordered intervals in [0,n); for odd r
    there is a central index n, and for even r use n=floor(m/2).
    Intervals with total length t have C(t-1,u-1) choices of positive
    lengths and C(n-t+u,u) choices of gaps. Their weight exponent is
    sum of u pair weights m-length plus the central index if present.
    """
    u,b=divmod(r,2)
    sign=(-1)**(r*(r+1)//2)
    if r==1: return fmpz_poly([-1]*((m+1)//2))
    if r>m: return fmpz_poly()
    poly=fmpz_poly()
    for n in range(u,(m+1)//2) if b else [m//2]:
        for t in range(u,n+1):
            e=u*m-t+b*n
            poly[e]+=sign*comb(t-1,u-1)*comb(n-t+u,u)
    return poly

def traces(m,lim,N):
    charpoly={r:char(m,r).truncate(lim+1) for r in range(1,min(m,N)+1)}
    charpoly={r:poly for r,poly in charpoly.items() if poly}
    tr=[fmpz_poly()]
    for k in range(1,N+1):
        p=-k*charpoly.get(k,fmpz_poly())
        for r,w in charpoly.items():
            if r>=k: break
            p-=w.mul_low(tr[k-r],lim+1)
        tr.append(p)
    return tr
def genus(M,H,q):
    # Shortest paths from zero in the residues modulo H give the Apéry set.
    dist=[M*H]*H
    dist[0]=0
    heap=[(0,0)]
    while heap:
        d,a=heappop(heap)
        if d>dist[a]: continue
        for step in M,q:
            b=(a+step)%H
            if d+step<dist[b]:
                dist[b]=d+step
                heappush(heap,(dist[b],b))
    return sum(v//H for v in dist)
def c(a,b):
    return F(comb(a+b,a),a+b)
def inspect(M,H,m,rooted):
    K=M//m
    p=M-m
    D=m*H-M
    q=(m-1)*H-2*M
    assert rooted%H==0
    L=rooted//H
    C=[c(M-j*m,H-j) for j in range(K+1)]
    d=[1]
    u=[1]
    for j in range(1,K+1):
        for y,sign in (d,-1),(u,1):
            value=F(sign*D,j)*sum(i*c(m*i,i)*y[j-i] for i in range(1,j+1))
            assert value.denominator==1
            y.append(int(value))
        assert j*d[j]==(-1)**j*D*comb(D-m*j-1,j-1)
        assert (D+(m+1)*j)*u[j]==D*comb(D+(m+1)*j,j)
        if j>1: assert D*u[j-1]>u[j]
    V=[sum(C[j]*d[j-i] for j in range(i,K+1)) for i in range(K+1)]
    assert V[0]==L and all(v>=0 for v in V) and V[K]>0
    R=L-C[0]+D*C[1]
    assert R==sum((D*u[j-1]-u[j])*V[j] for j in range(2,K+1))
    assert R.denominator==1 and R>=0 and (R>0)==(M<=2*p)
    if M==2*p: assert 2*R==p*(p*(H-4)-1)
    beta=comb(H+p-2,p)
    gamma=comb(H+p-2,p-1)
    assert D*C[1]==M*beta-H*gamma
    B=lambda i: 2*comb(H+i,i)+(M-i-1)*comb(H+i-1,i)
    E=B(p-1)+beta
    assert B(p)-E-C[0]+L==2*gamma+R
    g=genus(M,H,q)
    assert 2*g==(M-1)*(H-1)-4*sum(k//(m-1) for k in range(M))
    return L,int(R)
def trace_check():
    triples=defaultdict(list)
    for H in range(4,122):
        for M in range(4,122):
            if gcd(H,M)!=1 or (H-1)*(M-1)>360: continue
            for m in range(3,M):
                if (m-1)*H-2*M>max(M,H):
                    triples[m].append((M,H))
    for M,H in [(15,31),(18,37),(30,61),(45,91)]:
        triples[3].append((M,H))
    original=run_path(str(BASE/"code/stable205.py"))
    limit=defaultdict(int)
    for m,pairs in triples.items():
        for M,H in pairs:
            limit[m,H]=max(limit[m,H],M)
    original_cyclic=cache(original["cyclic"])
    total=positive=p3=boundary=0
    assert sum(map(len,triples.values()))==7016
    distribution=Counter()
    for m,pairs in sorted(triples.items()):
        tr=traces(m,max(M for M,H in pairs),max(H for M,H in pairs))
        for M,H in pairs:
            L,R=inspect(M,H,m,int(tr[H][M]))
            # Compare each result with the original cyclic DP and lattice sum.
            assert H*L == original_cyclic(m,H,limit[m,H])[M]
            other,_,correction = original["lattice"](M,H,M-m)
            assert (L,R)==(other,correction)
            distribution[M//m]+=1
            total+=L
            positive+=R>0
            p3+=M-m==3
            boundary+=M==2*m
    print('Cases',sum(distribution.values()),'sum',total,'K',sorted(distribution.items()))
    print('Strictly positive',positive,'p=3',p3,'M=2p',boundary)
    assert total==34942211362491094763087931041 and sum(distribution.values())==7016
    assert positive==1117 and p3==523 and boundary==135
    print('PASS characteristic polynomial, Newton sums, inverse series, signs, boundary, binomial simplification and Apéry genus')


def normalized_minima(gens):
    m = min(gens)
    assert gcd(*gens) == 1
    # d[j] is the minimal semigroup element in class j.
    d = [None] * m
    q = [(0, 0)]
    order = []
    while q:
        length, r = heappop(q)
        if d[r] is not None:
            continue
        order.append(r)
        d[r] = length
        for g in gens:
            nxt = (r+g)%m
            if d[nxt] is None:
                heappush(q, (length+g,nxt))
    assert len(order)==m and order[0]==0
    # x[r] is an Apéry representative of the stable class. The full set of
    # inequalities x[i] <= x[j]+d[i-j] is equivalent to semigroup stability.
    x = [0] * m
    def visit(pos):
        if pos == m:
            yield tuple(sorted(x))
            return
        i = order[pos]
        first, last = i, d[i]
        for j in order[:pos]:
            first = max(first,x[j]-d[(j-i)%m])
            last = min(last,x[j]+d[(i-j)%m])
        assert (first-i)%m == (last-i)%m == 0
        for x[i] in range(first,last+1,m):
            yield from visit(pos+1)
    yield from visit(1)

def counts(gens):
    total = fixed = 0
    for a in normalized_minima(gens):
        total += 1
        # Reflection reverses the centered sequence of representatives.
        fixed += all(a[j]+a[-1-j] == a[-1] for j in range(len(a)//2+1))
    return total, fixed

def reflection_check(out):
    def lines(base):
        return (out / (base+'.log')).read_text(encoding='ascii').splitlines()
    cases = {}
    for line in lines('pair205'):
        if line.startswith('M H '):
            m,h,p,q = map(int,line.split()[11:15])
            key = m,h,q
            assert q==(m-p-1)*h-2*m and key not in cases
        elif line.startswith('C '):
            cases[key]=list(map(int,line.split()[1:]))
    assert len(cases)==50
    for line in lines('laurent205'):
        if line.startswith('degrees '):
            key = tuple(map(int,line.split(' g ')[0].split()[1:]))
            if key in {(7,15,16),(9,10,12),(11,9,14)}:
                assert key not in cases
                cases[key] = list(map(int,line.split(' C ')[1].split()))
    tot = ref = 0
    for key,coeff in sorted(cases.items()):
        n,t = counts(key)
        print(*key,n,t)
        assert n==sum(coeff) and t==sum((-1)**j*c for j,c in enumerate(coeff))
        tot += n
        ref += t
    assert (len(cases),tot,ref)==(53,85423,3091)
    print('PASS residue-minima enumeration',len(cases),tot,ref)
    tot = ref = size = 0
    for line in lines('apery205'):
        if line and line[0].isdigit():
            a = line.split()
            key = tuple(map(int,a[0].split(',')))
            n,t = counts(key)
            assert [n,t] == list(map(int,a[2:4]))
            size += 1
            tot += n
            ref += t
    assert (size,tot,ref)==(10,826,130)
    print('PASS small examples',size,tot,ref)


if __name__ == "__main__":
    check_char()
    trace_check()
    reflection_check(BASE/"results")
