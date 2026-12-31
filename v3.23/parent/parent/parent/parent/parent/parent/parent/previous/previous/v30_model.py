"""GST v3.0, 11 December 2026. Model on the promised arrival family.
Python >= 3.10. Optional arguments: python forecast.py N k h t [t ...].
Use a list of N octal digits in cyclic order for jump()."""
from math import comb
import sys

B = ('7071000','707110','71661','107007','710770','1067007','7710770',
     '70067007','6710770','61067007','77710770','701167007','16600770',
     '71167007','106600770','761167007','6006600770','7661167007',
     '60107600770','7')
C='7007007'
Q=(1,2,4)
def sub(w,q):
    return w.translate(str.maketrans('16',str(q)+str(7-q)))
def phase(w,e):
    return ''.join(str(7-int(i)) for i in w) if e&1 else w
def W(q):
    return ''.join(sub('7007600770',x) for x in q[::-1])+C
def put(a,i,w):
    for j,c in enumerate(w):
        a[(i+j)%len(a)]=int(c)
def start(N,q,D):
    assert len(q)==1+len(D) and all(x in Q for x in q)
    assert all(x>=32 and x%2==0 for x in D) and N>=26+sum(D)
    a=[0]*N
    put(a,0,C)
    x=-7
    for b,d in zip(q,tuple(D)+(0,)):
        put(a,x,'707'+str(b))
        x-=d
    return a
def markers(a):
    N=len(a)
    return {i for i in range(N) if a[i]==a[(i+3)%N] and a[i] in (0,7)
            and a[(i+1)%N]==a[(i+2)%N]==7-a[i]}
def orient(a):
    N=len(a)
    H=markers(a)
    c,=[i for i in H if (i+3)%N in H]
    if len(H)>2:
        forward=(c-4)%N in H
    else:
        forward=any(a[(c-i)%N] for i in range(1,5))
    return (c,1) if forward else ((c+6)%N,-1)
# q is in arrival order. Each non-None entry in sched is the relative
# start of an unfinished encounter. Past gaps are never reconstructed.
def read(a):
    N=len(a)
    c,d=orient(a)
    w=''.join(str(a[(c+i*d)%N]) for i in range(N))
    e=int(w[0]=='0')
    m=(len(markers(a))-2)//2
    q=[]; sched=[]
    for j in range(1,m+1):
        z=int(w[-10*j+4])
        q.append(z if e else 7-z)
        sched.append(None)
    left=N-10*m
    cut=left
    while w[cut-4:cut]!='0000':
        cut-=1
        if cut<7: raise ValueError('outside the input family')
    b=w[cut:left]
    if b=='7':
        sched[-1]=-19
    elif b:
        (u,v),=[(i,x) for i in range(19) for x in Q if sub(B[i],x)==b]
        q.append(v);sched.append(-u)
    i=cut-1
    while i>=7:
        if w[i]=='0':
            i-=1
        else:
            assert w[i-3:i]=='707' and int(w[i]) in Q
            sched.append(-10*len(q)-7-(i-3-N))
            q.append(int(w[i])); i-=4
    return c,d,e,tuple(q),tuple(sched)
def remaining(a):
    last=read(a)[4][-1]
    return 0 if last is None else 20+last
def jump(a,horizon):
    assert horizon>=0
    c,d,e,q,s=read(a)
    out=[0]*len(a)
    m=0
    for j,r in enumerate(s):
        if r is None or horizon-r>=20:
            m=j+1
        elif horizon<r:
            put(out,-10*j-7+horizon-r,'707'+str(q[j]))
        elif horizon-r==19:
            m=j+1
            put(out,-10*m-1,'7')
        else:
            b=sub(B[horizon-r],q[j])
            put(out,-10*j-len(b),b)
    put(out,-10*m,phase(W(q[:m]),e+horizon))
    ret=[0]*len(a)
    for i,x in enumerate(out):ret[(c+d*i)%len(a)]=x
    return ret

def words(n):
    assert n>=1
    return (3**n+3)//6
def bounds(N,k,h):
    assert k>=17 and 2*k<N and h>=0
    return max(32,2*((k+h-5)//2)),2*((N-k-11)//2)
def profiles(N,k,h):
    L,U=bounds(N,k,h)
    for p in range(1,2+(U-L)//32):
        b=(U-L-32*(p-1))//2
        yield p,b,L+10+22*(p-1)
def survivors(p,b,A,t):
    # A is the earliest completion of the last arrival for p gaps
    ans=int(t>=A)
    for r in range(1,p+1):
        a=A-22*(p-r)
        if r>1 and t<a-22:break
        v=max(0,(t-a)//2+1)
        if v<=b:ans+=comb(b-v+p-r+1,p-r+1)
    return ans
def count(N,k,h,t):
    assert t>=h
    return 1+sum(words(p+1)*survivors(p,b,A,t) for p,b,A in profiles(N,k,h))
def spectrum(N,k,h):
    # maps remaining updates at h to counts of initial isomorphism classes
    ans={max(0,20-h):1}
    for p,b,A in profiles(N,k,h):
        for v in range(b+1):
            r=A+2*v-h
            ans[r]=ans.get(r,0)+words(p+1)*comb(v+p-1,p-1)
    return dict(sorted(ans.items()))
if __name__=='__main__':
    N,k,h,*T=list(map(int,sys.argv[1:])) or [120,20,30,30,54,76,88,98,10**12]
    print('N,k,h',N,k,h,'L,U',bounds(N,k,h))
    print('remaining updates at h -> initial classes',spectrum(N,k,h))
    for t in T:print('absolute update',t,'distinct states',count(N,k,h,t))
