"""Check the chart cover and separate every common slope by exact contact."""
from layers143 import I,H,D,cases,schedule,fraction
from faces142 import charts,sheared,Z,P,S,NAMES,nmod_poly
from flint import fmpq_poly,fmpq
from math import comb,gcd
from pathlib import Path
import json
Q=fmpq_poly([0,1])
data=charts()
def code(x):
    return NAMES.index(str(x))

def mod(f):
    return nmod_poly([int(c.p)*pow(int(c.q),-1,P)%P for c in f.coeffs()],P)

def read():
    records=json.loads((Path(__file__).resolve().parents[1]/'data/layers143.json').read_bytes())
    jets={}
    for (job,l,h,c,vals),(expect,lo,hi,num,prev) in zip(records,schedule(),strict=True):
        assert tuple(job)==expect and (l,h,c)==(lo,hi,num)
        if h:
            assert len(vals)==job[-2]
            jets[tuple(job[:5])]=[fmpq_poly([fmpq(x) for x in row]) for row in vals]
    return jets

def residues():
    surviving=[]
    for i in range(11):
        for j in range(11):
            if all(not f[0,0] for pair in (data[i,j],data[j,i]) for f in pair):
                if i<=j:
                    surviving.append((i,j))
    special=[(0,10),(1,2),(1,3),(2,2),(3,3),(4,4),(4,6),(4,7)]
    ordinary=set(tuple(sorted((code(a),code(b)))) for a,b,s in cases)
    assert len(ordinary)==9 and sorted(ordinary.union(special))==surviving
    print('Unordered centers:',len(surviving))
    print(' '.join('('+NAMES[i]+','+NAMES[j]+')' for i,j in surviving))

def layer(mat,A,B,m,a,b):
    assert m//min(A,B)<95
    result=Z*0
    for j in range(m//B+1):
        i,r=divmod(m-j*B,A)
        if r==0:
            result[j]=int(mat[i,j])*pow(fraction(a)[1],-i,P)*pow(fraction(b)[1],-j,P)%P
    return result

def strip(f,x):
    assert f
    while f(x)==0:
        f,rem=divmod(f,(f**0)*(-x)+ (Q if isinstance(f,fmpq_poly) else Z))
        assert not rem
    return f

def clean(f,origin):
    f=strip(f,0)
    if origin:
        f=strip(strip(f,1),-1)
    return f

def swapped(jets,a,b,s,A,B,m,n,d):
    out=[Q*0 for _ in range(d)]
    for k,f in enumerate(jets[a,b,s,A,B] if s else jets[b,a,s,B,A]):
        for j,c in enumerate(f.coeffs()):
            if not c:continue
            if not s:
                i,rem=divmod(n+k-A*j,B)
                assert not rem and i>=0
                out[k][i]=c
            else:
                assert m==n and B>A and a==b==0
                i,rem=divmod(m+k-B*j,A)
                assert not rem and i>=0
                for h in range(i+1):
                    degree=k+(B-A)*h
                    if degree>=d:break
                    out[degree][j+h]+=c*comb(i,h)*s**(i-h)*(-s)**j
    return out

def coefficient(series,shift,H):
    # Coefficient of t^k after replacing Z by Z+shift(t) modulo H.
    k=len(shift)-1
    zero=0*H
    ans=zero
    powers=[H**0]+[zero]*k
    for h in range(k+1):
        for j in range(k+1-h):
            if not powers[k-j]:continue
            f=series[j]
            der=0*H
            for i in range(h,f.degree()+1):
                der[i-h]=f[i]*comb(i,h)
            ans=(ans+(der%H)*powers[k-j])%H
        powers=[sum((powers[i]*shift[r-i] for i in range(r)),zero)%H for r in range(k+1)]
    return ans

def lift_one(f,g,H,shift):
    assert not (f[0]%H or g[0]%H)
    one,inv,_=f[0].derivative().xgcd(H)
    assert one==1
    shift=shift+[0*H]
    shift[-1]=(-inv*coefficient(f,shift,H))%H
    assert not coefficient(f,shift,H)
    return shift,coefficient(g,shift,H)

def contact(F,G,f,g,origin,d):
    h=clean(F[0].gcd(G[0]),origin)
    if d==0:
        assert h.degree()==0
        return '-'
    assert [mod(t) for t in f]==F[:d] and [mod(t) for t in g]==G[:d]
    H=clean(f[0].gcd(g[0]),origin)
    assert H.degree()==h.degree()>0 and mod(H)==h and h.gcd(h.derivative())==1
    if F[0].derivative().gcd(h).degree():
        F,G,f,g=G,F,g,f
    assert F[0].derivative().gcd(h)==1
    shift=[0*Q]
    counts=[]
    for k in range(1,d):
        shift2,res=lift_one(f,g,H,shift)
        sh,bar=lift_one(F,G,h,[mod(c) for c in shift])
        assert sh==[mod(c) for c in shift2] and mod(res)==bar
        shift=shift2
        H=H.gcd(res)
        prev=h.degree()
        h=h.gcd(bar)
        counts.append(prev-h.degree())
        assert h.degree()>0 and mod(H)==h
    sh,bar=lift_one(F,G,h,[mod(c) for c in shift])
    assert bar.gcd(h)==1
    counts.append(h.degree())
    return ','.join(str(c) for c in counts)

def main():
    residues()
    exact=read()
    print('a b s A B m n common roots separated by order')
    for (a,b,s),rows in cases.items():
        x=sheared(data[code(a),code(b)][0],s)
        y=sheared(data[code(b),code(a)][0].transpose(),s)
        prev=None
        for A,B,m,n,d in rows:
            assert gcd(A,B)==1
            for w,q in [(x,m),(y,n)]:
                assert all(not w[i,j] for i in range(q//A+1) for j in range((q-A*i-1)//B+1))
            F=[layer(x,A,B,m+k,a,b) for k in range(d+1)]
            G=[layer(y,A,B,n+k,a,b) for k in range(d+1)]
            support={((m-B*j)//A,j) for j,c in enumerate(F[0].coeffs()) if c}
            assert support and G[0]
            if prev is None:
                if a!=b:assert any(i==0 for i,j in support)
                else:assert A==B==1
            else:
                assert pa*B>pb*A and len(prev&support)==1
            prev,pa,pb=support,A,B
            if s and A==B:continue
            f=exact[a,b,s,A,B] if d else []
            g=swapped(exact,a,b,s,A,B,m,n,d) if d else []
            line=contact(F,G,f,g,a==b==s==0 and A==B,d)
            print(a,b,s,A,B,m,n,line,flush=True)
        assert any(j==0 for i,j in prev)
    print('Every shared nonzero slope separates. All sectors and axes covered.')

if __name__=='__main__':
    main()
