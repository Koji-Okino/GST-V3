"""Construct and certify the seven fixed-offset families. No random choices."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name('limit.py').resolve()))
from flint import fmpz_mat
from collections import Counter
from fractions import Fraction

from math import prod,gcd,comb,isqrt
from flint import fmpz_mpoly_ctx, nmod_mat
ctx=fmpz_mpoly_ctx.get(['N','y'])
N,y=ctx.gens()
one=N*0+1
def fall(x,n):
    assert n>=0,n
    return prod((x-i for i in range(n)),start=one)
def parts(t,hi,lo=1):
    if t==0: yield ()
    elif t>0:
        for j in range(lo,min(t,hi)+1):
            for a in parts(t-j,hi,j): yield (j,)+a

# Selected subset: at most n exceptional slots, v fixed fours.
def prof(u,H,n=999):
    for x in range(u+1):
        for D in range(x//2+1):
            for p in parts(x-2*D,H-4):
                for v in range(1+(u-x)//4):
                    z=u-x-4*v
                    if z==1: continue
                    for L in [len(p)+D]:
                        if L<=n and v+L<=n: yield (z%2,(z-3*(z%2))//2,D,p,v)
def scols(t,H,n=999):
    return [(j,tuple(i+2 for i in a)) for j in range(t//2+1) for i in range(t-2*j+1) for a in parts(i,H-2) if len(a)<=n+j]
def tests(u,H,n=999):
    return list(prof(u,H,n))
def dim(delta,H,eta,n=999):
    t=delta-eta-1
    x=len(scols(t,H,n))
    b=len(scols(t-H+3,H,n-1))
    pi=sum(len(list(parts(delta-i-j,H,2))) for j in range(2,min(H,delta+1)) for i in range(1,j))
    return x-b-pi
def make(test):
    f3,f2,D,p,v=test
    fixed=(2,)*f2+(3,)*f3+(4,)*v
    extra=[((3,3),(2,2,2))]*D+[((4+j,),(2,2+j)) for j in p]
    return fixed,extra

# Polynomial continuation after clearing the denominators.
def row(test,cols,u,make=make):
    fixed,extra=make(test)
    assert sum(fixed)+sum(sum(a)-4 for a,b in extra)==u
    L=len(extra)
    F=len(fixed)+sum(len(i[0])-1 for i in extra)
    x=y-F
    J=max(j for j,c in cols)
    K=J
    assert all(j+len(c)-c.count(3)<=K for j,c in cols)
    out=[0*one for _ in cols]
    bitset=[]
    def sub(prefix,U,cur):
        if not U:
            bitset.append((prefix,cur));return
        (a,b),*U=U
        sub(prefix,U,cur+a)
        sub(prefix+1,U,cur+b)
    sub(0,extra,fixed)

    for (l,parts),num in Counter(bitset).items():
        m=2*(F+l)-parts.count(2)
        assert parts.count(3)<=m<=u
        for r in range(J+1):
            s=x+r
            factor=num*fall(x+J,J-r)*fall(x-N+r-1,r)*fall(s,l)*fall(N-s,L-l)*fall(2*y+2*r-m,u+2*r-m)
            for i,(j,c) in enumerate(cols):
                if r>j:continue
                f=prod(fall(parts.count(z)+(N-L-s+l if z==4 else 0),c.count(z)) for z in set(c))
                if f:
                    out[i]+=(-1)**r*comb(j,r)*factor*f*fall(2*y-N+K,K+m+j-len(c)-2*r)
    return out
def ev(a,n,b,P):return sum(int(c)*pow(n,r,P)*pow(b,s,P) for (r,s),c in a.to_dict().items())%P
def piv(A):
    A,r=A.rref()
    return [next(j for j in range(A.ncols()) if A[i,j]) for i in range(r)]
def get(delta,eta,H,n=999):
    t=delta-eta-1;u=delta-2*eta
    cols=scols(t,H,n)
    ts=tests(u,H,n)
    A=[row(t0,cols,u) for t0 in ts]
    return cols,ts,A

# Extract row and column contents and condense a sparse pivot.
def simpledet(A):
    den=[]
    poly=[]
    sg=1
    A=[r[:] for r in A]
    while len(A)>1:
        for step in range(2):
            for i,r in enumerate(A):
                g=next(x for x in r if x)
                for x in r:
                    if x:
                        g=g.gcd(x)
                        if g==1:break
                if g!=1:
                    poly.append(g)
                    A[i]=[x//g for x in r]
                    assert all(g*u==v for u,v in zip(A[i],r))
            A=list(map(list,zip(*A)))
        n=len(A)
        ex=[sum(bool(z) for z in r) for r in A]
        ey=[sum(bool(z) for z in r) for r in zip(*A)]
        _,i,j=min(((ex[i]-1)*(ey[j]-1)+v.total_degree(),i,j) for i,r in enumerate(A) for j,v in enumerate(r) if v)
        if i:A[0],A[i]=A[i],A[0];sg=-sg
        if j:
            for r in A:r[0],r[j]=r[j],r[0]
            sg=-sg
        f=A[0][0]
        if f!=1:den.append((f,n-2))
        A=[[f*u-v*r[0] for u,v in zip(r[1:],A[0][1:])] for r in A[1:]]
    poly.append(sg*A[0][0])
    fs={}
    m=Counter()
    k=Fraction(1)
    for r,u in [(r,1) for r in poly]+[(r,-u) for r,u in den if u]:
        a,b=r.factor()
        k*=Fraction(int(a))**int(u)
        z=one*int(a)
        for q,j in b:
            z*=q**int(j)
            fs[str(q)]=q
            m[str(q)]+=int(j)*int(u)
        assert z==r
    assert k.denominator==1 and min(m.values(),default=0)>=0
    return int(k),[(fs[z],m[z]) for z in sorted(m) if m[z]]

def specialize(a,n,h,e,D):
    # None denotes a free parameter. For fixed h scale every entry by h^D.
    if n is not None:
        return a.subs({'N':n})
    if h is None:
        return a
    out=Counter()
    for (i,j),c in a.to_dict().items():
        i,j=int(i),int(j)
        for r in range(0 if e else j,j+1):
            out[(i+r,0)]+=int(c)*comb(j,r)*2**r*(-e)**(j-r)*h**(D-j)
    return ctx.from_dict(dict(out))


def linear_roots(f,axis):
    assert f and f.degrees()[1-axis]<=0
    a,b=f.factor()
    q=one*int(a)
    roots=[]
    for g,i in b:
        q*=g**int(i)
        if g.total_degree()==1:
            roots.append(-Fraction(int(g(0,0)),int(g(1,1)-g(0,0))))
    assert q==f
    return roots


# Audit the short divisor list from (42) without factoring the specialized
# polynomial. A rational root would reduce to a root modulo each prime
# that does not divide the leading coefficient.
def obstruction(z):
    assert z and z.degrees()[0] <= 0
    lead = next(int(t) for (a, j), t in z.to_dict().items()
                if j == z.degrees()[1])
    for prime in (59, 61, 131):
        assert all(prime % i for i in range(2, 1+isqrt(prime)))
        if lead % prime and all(int(z(0, x)) % prime for x in range(prime)):
            return prime
    raise AssertionError(str(z))


divisor_tests = []


def zeros(f,n,h,e,u,cap):
    if h is not None:
        for z in linear_roots(f,0):
            if z.denominator==1 and z>=u:
                yield int(z),h
        return
    if n is not None:
        for c in linear_roots(f,1):
            if c>0:
                z=(2*n-e)/c
                if z.denominator==1 and z>=cap:
                    yield n,int(z)
        return
    i,j=map(int,f.degrees())
    if j==0:
        assert all(z.denominator!=1 or z<u for z in linear_roots(f,0)),f
        return
    # A constant leading coefficient in y is divisible by H at a zero.
    top=[(int(a),int(t)) for (a,b),t in f.to_dict().items() if b==j]
    if len(top)==1 and top[0][0]==0 and abs(top[0][1])<cap:
        return
    # After multiplying by 2^i H^j and reducing modulo M.
    rhs=sum(int(t)*e**int(a)*2**(i-int(a)) for (a,b),t in f.to_dict().items() if b==0)
    C=abs(rhs)
    cases=[]
    divisor_tests.append((rhs,cases))
    assert C and C<10**7,(f,C)
    for M in range(2*u-e,C+1,2):
        if C%M==0:
            b=(M+e)//2
            z=f.subs({'N':b})
            cases.append((M,obstruction(z)))
            yield from zeros(z,b,None,e,u,cap)


def admissible(n,h,e):
    M=2*n-e
    return gcd(M,h)==1 and (M-3)*h-2*M>max(M,h)


def modular(A,n,h,e):
    P=10009
    b=53 if n is None else n
    c=313 if h is None else ((2*b-e)*pow(h,-1,P))%P
    return nmod_mat([[ev(a,b,c,P) for a in r] for r in A],P)

def certificate(d,e,n,h,cap,cc,tt,AA,stats):
    # The sentinel 999 removes length truncation in lists of weight <=8.
    u=d-2*e
    H=h or cap
    b=n or 999
    t=d-e-1
    target=dim(d,H,e,b)
    cols=scols(t,H,b)
    tests0=tests(u,H,b)
    ci=[cc.index(z) for z in cols]
    ri=[tt.index(z) for z in tests0]
    A=[[AA[i][j] for j in ci] for i in ri]
    L=modular(A,n,h,e)
    assert L.rank()==target,(d,e,n,h,L.rank(),target)
    key=(d,e,n or '*',h or '*',target)
    if n is not None and h is not None:
        stats['points']+=1
        print(*key,'mod')
        return
    rows,columns=piv(L.transpose()),piv(L)
    D=max(int(A[i][j].degrees()[1]) for i in rows for j in columns)
    C=[[specialize(A[i][j],n,h,e,D) for j in columns] for i in rows]
    a,fs=simpledet(C)
    assert a
    for z,w in [(31,17),(47,29)]:
        left=fmpz_mat([[v(z,w) for v in r] for r in C]).det()
        right=a*prod(f(z,w)**b0 for f,b0 in fs)
        assert left==right
        stats['substitutions']+=1
    suspects=set()
    for f,b0 in fs:
        for m,l in zeros(f,n,h,e,u,cap):
            if admissible(m,l,e):
                suspects.add((m,l))
    for m,l in sorted(suspects):
        assert modular(A,m,l,e).rank()==target
    stats['exceptions']+=len(suspects)
    stats['minors']+=1
    stats['factors']+=len(fs)
    print(*key,'rows',*rows,'cols',*columns,'scale_exp',D if h else 0)
    print('det',a,' '.join('('+str(f)+')^'+str(b0) for f,b0 in fs))
    print('exceptions',sorted(suspects),flush=True)


def main():
    stats=Counter()
    for e in (0,1):
        for d in range(6,9+e):
            u=d-2*e
            cap=u+4
            assert d-e-1<=u and d-e-1-cap+3<0
            cc,tt,AA=get(d,e,cap)
            print('Band',d,e,cap,len(cc),len(tt),dim(d,cap,e),flush=True)
            for n in [None]+list(range(3,u)):
                for h in [None]+list(range(5,cap)):
                    if h and e==0 and h%2==0:continue
                    if n and h and not admissible(n,h,e):continue
                    certificate(d,e,n,h,cap,cc,tt,AA,stats)
    assert [a for a, _ in divisor_tests]==[4,-2304,-324,8,-20,-864]
    assert [len(cases) for _,cases in divisor_tests]==[0,19,6,0,0,1]
    for rhs,cases in divisor_tests:
        print('Divisibility (42) RHS',rhs,'pairs (M, prime)',cases)
    lower(stats)
    print('Totals',sorted(stats.items()))



def lower(stats):
    # Here N=p+1, M<=2N-2, H>=7. Use all missing-column tests.
    for u in (4,5,6):
        for h in range(7,u+5):
            for n in [None]+list(range(4,u)):
                b=n or 999
                ts=tests(u,h,b)
                cc=scols(u+1,h,b)
                A=[row(t,cc,u) for t in ts]
                cols=piv(modular(A,n,None,0))
                assert len(cols)==len(ts)
                assert all(len(cc[i][1]) <= (n or u)+cc[i][0] for i in cols)
                C=[[specialize(A[i][j],n,None,0,0) for j in cols] for i in range(len(ts))]
                a,fs=simpledet(C)
                print('Lower',u,h,n or '*',len(ts),'columns',*cols)
                print('det',a,' '.join('('+str(f)+')^'+str(b0) for f,b0 in fs))
                for z,w in [(31,17),(47,29)]:
                    assert fmpz_mat([[v(z,w) for v in r] for r in C]).det()==a*prod(
                        f(z,w)**b0 for f,b0 in fs)
                    stats['substitutions']+=1
                for f,_ in fs:
                    if n:
                        for r in linear_roots(f,1):
                            if r<=0:continue
                            for m in range(n+2,2*n-1):
                                H=m/r
                                if H.denominator!=1 or H<h or (h<u+4 and H!=h):continue
                                assert gcd(m,int(H))!=1 or (m-n)*int(H)-2*m<=max(m,H),(u,h,n,m,H,r)
                        continue
                    i,j=map(int,f.degrees())
                    if j==0:
                        assert all(z.denominator!=1 or z<u for z in linear_roots(f,0))
                        continue
                    high=[(int(a0),int(t)) for (a0,b0),t in f.to_dict().items() if b0==j]
                    assert len(high)==1 and high[0][0]==0
                    if abs(high[0][1])<h:continue
                    assert h<u+4 and abs(high[0][1])==h and (
                        f==2*N-h*y-1 or f==2*N-h*y or f==2*N-h*y+1),f
                stats['lower']+=1
                stats['lower_factors']+=len(fs)
                assert a


def value(p,H,d,u):
    # Here d=2p-M. Used only if 3M+6>4(p+1)+u.
    n=p+1
    k=4*n+u
    M=2*p-d
    t=k-M-1-2*n
    assert 3*M+6>k
    pairs=sum(len(list(parts(k-2*M-i-j,H,2))) for j in range(2,H) for i in range(1,j))
    return len(scols(t,H,n))-len(scols(t-H+3,H,n-1))-pairs-len(tests(u,H,n))


def low_coefficients():
    count=0
    for p in range(3,7):
        for H in (7,9,11):
            for u in range(1,7):
                val=value(p,H,0,u)
                I=[0]+list(range(2,p+1))
                plus=sum(i+j+2*r==u-1 for i in I for j in I if i<=j for r in range((H-5)//2))
                minus=sum(i+j+2*r==u for i in I for j in I if i<j for r in range((H-3)//2))
                assert plus+minus==val,(p,H,u,val,plus,minus)
                count+=1
    print('Boundary coefficient identities',count)
    for p,H,expected in [(5,17,2),(6,11,4),(6,13,3)]:
        c=value(p,H,2,4)
        assert c==expected
        print('Deficit two',p,H,c)


def direct():
    # Same test indices, direct signed subsets, without pole expansion or elimination.
    from itertools import product
    from functools import lru_cache
    from math import factorial
    @lru_cache(None)
    def ft(a,b):
        assert b>=0
        return prod((a-i for i in range(b)),start=1)
    @lru_cache(None)
    def raw(D,m,c,n):
        if any(i<j for i,j in zip(D,m)):
            return 0
        return prod(ft(i,j) for i,j in zip(D,m))*ft(c,sum(D)-sum(m))/ft(c,sum(D)-n+1)
    entries=subsets=rows=0
    n,h=4,13
    for M,values in [(8,range(6,9)),(7,range(4,8)),(6,range(4,7))]:
        c=Fraction(M,h)
        for u in values:
            t=u+2*n-1-M
            cols=scols(t,h,n)
            J=t//2
            multipliers=[tuple(((2,)*(n+j-len(a))+a).count(i) for i in range(2,h+1))
                         for j,a in cols]
            for test in tests(u,h,n):
                f2=test[1]
                fixed=(2,)*f2+(3,)*test[0]+(4,)*test[4]
                groups=[((3,3),(2,2,2))]*test[2]+[((i+4,),(2,i+2)) for i in test[3]]
                L=len(groups)
                groups+=[((4,),(2,2))]*(n-L)
                x=c+n-len(fixed)-sum(len(a) for a,b in groups)
                coeff=ft(x,n+1)/((-1)**n*factorial(n))
                coeff*=ft(n,L)*ft(x+J,J)*ft(2*c-n+J,J)*ft(2*c,u)/ft(2*c,n)
                sums=[Fraction(0) for _ in cols]
                for mask in product((0,1),repeat=n):
                    D=fixed+tuple(i for g,b in zip(groups,mask) for i in g[b])
                    assert sum(D)==4*n+u
                    d=tuple(D.count(i) for i in range(2,h+1))
                    for i,m in enumerate(multipliers):
                        sums[i]+=(-1)**sum(mask)*raw(d,m,c,n)
                    subsets+=1
                for z,(j,_),poly in zip(sums,cols,row(test,cols,u)):
                    assert coeff*factorial(j)*z==sum(int(w)*n**int(r)*c**int(s)
                                                   for (r,s),w in poly.to_dict().items())
                    entries+=1
                rows+=1
    print('Direct rational rows subsets entries',rows,subsets,entries)


if __name__=='__main__':
    assert all(10009%i for i in range(2,101))
    direct()
    low_coefficients()
    main()

