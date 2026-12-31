"""Exact certificates restricting three double splits. No numerical solver required."""
from itertools import pairwise, product
from math import gcd
import json
from four120 import (DATA, contrasts, orders, possible, check_orders, validate, covered,
                     check_bilinear, pair_system)


def grow3(w,D=''):
    if len(D)==3:
        yield w,D
        return
    for q in 'FHIJLNO':
        if q in w.upper() or D and q<D[-1]:
            continue
        for i in range(1,len(w)+1):
            for c in (q,q.lower()):
                u=w[:i]+c+w[i:]
                if possible(u,D+q):
                    yield from grow3(u,D+q)


def refined(w,D,q,r,mask,sector):
    """Use x-coordinates Q=infinity, R=0 and y=-1/x."""
    n=len(w)
    marks=[j for j in range(n) if w[j].upper() not in (q,r)]
    hidden=[c for c in 'FHIJLNO' if c not in w.upper()]
    m=len(marks)+len(hidden)+1
    def unit(k):return tuple(int(i==k) for i in range(m))
    zero=unit(-1)
    def diff(a,b):return tuple(x-y for x,y in zip(a,b))
    def vecs(q,r):
        start=w.upper().index(q)
        path=(w+w.swapcase())[start:start+n+1]
        idx=path.upper().index(r)
        coords=[unit(marks.index((start+j)%n)) if (start+j)%n in marks else zero for j in range(n+1)]
        A=set(diff(coords[i],coords[i+1]) for i in range(1,n-1))
        E=set()
        res=set()
        for f,t in contrasts:
            if not f[q]:continue
            z=list(unit(m-1))
            for j,c in enumerate(path[1:-1],1):
                if f[c]:continue
                z=[a-b*(1+int(c.upper() in D)) for a,b in zip(z,coords[j])]
            for j,c in enumerate(hidden):
                if not f[c]:z[len(marks)+j]-=1
            z=tuple(z)
            pos=[j for j,c in enumerate(path) if f[c]]
            gaps=[]
            for i,j in pairwise(pos):
                parity=sum(1+int(c.upper() in D) for c in path[i+1:j])
                if f[path[i]]*f[path[j]]*(-1)**parity<0:gaps.append((i,j))
            assert len(gaps)<=t and (t-len(gaps))%2==0
            if f[r] and t in (1,2):
                sign=(-1)**sum(j<=idx for i,j in gaps)
                res.add((t,z,sign,len(gaps)))
            if t==0:E.add(z)
            elif len(gaps)==t:
                if gaps[0][0]>0:
                    low=tuple(sum(coords[i][k] for i,j in gaps) for k in range(m))
                    A.add(diff(low,z))
                if gaps[-1][1]<n:
                    high=tuple(sum(coords[j][k] for i,j in gaps) for k in range(m))
                    A.add(diff(z,high))
        return sorted(A),sorted(E),sorted(res)
    A,E,V=vecs(q,r)
    B,F,W=vecs(r,q)
    # A degree-two residual has the same product sign in either chart.
    assert {e for e in V if e[0]==2}=={e for e in W if e[0]==2}
    assert {e[1] for e in V if e[0]==1}=={e[1] for e in W if e[0]==1}
    U=[unit(i) for i in range(m)]
    def prod(a,b):return tuple(x*y for x in a for y in b)
    X=prod(U[0],U[0])
    strict=[prod(a,b) for a in A for b in B]
    weak=[]
    eq=[prod(e,u) for e in E for u in U]+[prod(u,f) for f in F for u in U]
    for i in range(1,len(marks)):eq.append(diff(prod(U[i],U[i]),X))
    for i in range(len(marks),len(marks)+len(hidden)):
        T=prod(U[i],U[i]);weak.append(diff(prod(zero,zero),T));strict.append(diff(T,tuple(4*a for a in X)))
    for t,z,s,l in V:
        T=prod(z,z)
        if t==1:eq.append(diff(T,X))
        if t==2:weak.append(tuple(-s*a for a in T))
        if t==2 and l==2 and s==1:strict.append(diff(tuple(4*a for a in X),T))
    u1=[];u2=[]
    if not sector:
        # Mask entries +/-1 impose opposite weak signs in the two charts.
        for i,t in enumerate(mask,len(marks)):
            if not t:continue
            u1.append(tuple(-t*x for x in U[i]))
            u2.append(tuple(t*x for x in U[i]))
    else:
        # For the next chart the stored coordinate is translated by -1.
        poles=[c.upper() for c in w if c.upper() in D]
        h=poles.index(q)
        assert poles[(h+1)%3]==r
        anchor=marks.index(w.upper().index(poles[(h+2)%3]))
        for i,t in enumerate(mask,len(marks)):
            if t<0:continue
            z=t if t==3 else (t-h)%3
            def f(a,b):return tuple(a*x+b*y for x,y in zip(U[i],U[anchor]))
            if z==0:
                u1.append(f(1,0))
                u2.append(f(-1,0))
            else:
                if z==2:u1.append(f(-1,2))
                else:u1.extend([f(-1,0),f(1,-2)])
                if z==1:u2.append(f(1,-2))
                else:u2.extend([f(-1,2),f(1,0)])
    weak.extend(prod(a,b) for a in u1 for b in B)
    weak.extend(prod(a,b) for a in A for b in u2)
    weak.extend(prod(a,b) for a in u1 for b in u2)
    return strict,weak,eq


def triple(w,d):
    """Embed the three pair systems in adjacent products of normalized charts."""
    poles=[c.upper() for c in w if c.upper() in d]
    hidden=[c for c in 'FHIJLNO' if c not in w.upper()]
    common=[j for j,c in enumerate(w) if c.upper() not in d]
    m=len(common)+len(hidden)+2
    D=1+3*m*(m-1)
    groups=[[],[],[]]
    for h in range(3):
        q,r,s=[poles[(h+k)%3] for k in range(3)]
        labels=[j for j,c in enumerate(w) if c.upper() not in (q,r)]
        perm=[0 if w[j].upper()==s else common.index(j)+1 for j in labels]+list(range(len(common)+1,m))
        sub=[1]*len(labels)+[2]*len(hidden)+[9]
        A,B,E=pair_system(w,d,q,r)
        def single(h,i):return 1+h*(m-1)+i-1 if i else 0
        def dbl(i,j):
            if not j:return single(h,i)
            if not i:return single((h+1)%3,j)
            return 1+3*(m-1)+h*(m-1)**2+(i-1)*(m-1)+j-1
        for target,rows in zip(groups,[A,B,E]):
            for row in rows:
                f=[0]*D
                for t,a in enumerate(row):
                    if a:
                        i,j=divmod(t,m)
                        if perm[j]:f[dbl(perm[i],perm[j])]+=a
                        f[single(h,perm[i])]-=a*sub[j]
                target.append(f)
    return groups


def verify_rows(groups,coefficients):
    strict,weak,eq=groups
    rows=strict+weak+eq
    assert coefficients and coefficients[0][0]<len(strict)
    assert gcd(*(v for j,v in coefficients))==1
    accumulator=[0]*len(rows[0])
    prev=-1
    for j,v in coefficients:
        assert type(j)==type(v)==int and prev<j<len(rows) and v
        assert j>=len(strict)+len(weak) or v>0
        prev=j
        for k,x in enumerate(rows[j]):
            accumulator[k]+=x*v
    assert not any(accumulator)


def verify_masks(w,d,leaves,sector):
    size=sum(c not in w.upper() for c in 'FHIJLNO')
    alphabet=range(4) if sector else (-1,1)
    unused=-1 if sector else 0
    remaining=set(product(alphabet,repeat=size))
    for q,r,mask,cert in leaves:
        assert len(q)==len(r)==1 and q in d and r in d and q!=r
        assert len(mask)==size and all(type(c)==int and (c in alphabet or c==unused) for c in mask)
        part=set(product(*(alphabet if c==unused else [c] for c in mask)))
        assert part<=remaining
        remaining-=part
        verify_rows(refined(w,d,q,r,mask,sector),cert)
    assert not remaining


def read(k):
    return json.loads((DATA/(k+'.json')).read_text('ascii'))


def main():
    check_orders()
    old,previous,linear=map(read,('cert','oneaxis','three_linear'))
    assert set(old)==set(previous)==set(linear)==set(map(str,orders))
    assert [sum(map(len,d.values())) for d in (old,previous,linear)]==[49,162,291]
    remaining=set()
    counts={}
    for i,w0 in orders.items():
        initial=list(grow3(w0))
        assert len(initial)==len(set(initial))
        c=[len(initial)]
        for group in (old,previous,linear):
            records=group[str(i)]
            validate(w0,records)
            initial=[(w,d) for w,d in initial if not covered(w,d,records)]
            c.append(len(initial))
        counts[i]=c
        remaining.update((i,w,d) for w,d in initial)
    print('Linear certificates by group:',49,162,291)
    print('New linear certificates by number of retained poles:',
          *(sum(len(d)==j for records in linear.values() for w,d,q,cert in records) for j in (1,2,3)))
    for name,num in zip(('pairs','joint','signs','sectors'),(132,1,19,8)):
        records=read('three_'+name)
        assert len(records)==num
        allcert=[]
        for i,w,d,*args in records:
            remaining.remove((i,w,d))
            if name=='pairs':
                q,r,cert=args
                assert len(q)==len(r)==1
                check_bilinear(w,d,q,r,cert)
                allcert.append(cert)
            elif name=='joint':
                cert,=args
                verify_rows(triple(w,d),cert)
                allcert.append(cert)
            elif name=='signs':
                q,r,sub=args
                leaves=[[q,r,mask,coeff] for mask,coeff in sub]
                verify_masks(w,d,leaves,False)
                allcert.extend(leaf[-1] for leaf in leaves)
            else:
                leaves,=args
                verify_masks(w,d,leaves,True)
                allcert.extend(leaf[-1] for leaf in leaves)
        print(name,'words',num,'certificates',len(allcert),'largest multiplier',
              max(abs(v) for co in allcert for j,v in co))
        for i in counts:counts[i].append(sum(r==i for r,w,d in remaining))
    print('row initial 119 120 linear pairs joint signs sectors')
    for i,c in counts.items():print(i,*c)
    totals=list(map(sum,zip(*counts.values())))
    assert totals==[1859,1368,716,178,46,45,26,18]
    print('total',*totals)
    expected=list(map(tuple,read('three_left')))
    assert len(expected)==len(remaining) and set(expected)==remaining
    print('Remaining signed words by representative and double letters')
    for i,w,d in sorted(remaining):print(i,w,d)
    print('All integer identities and all finite sign covers verified.')


if __name__=='__main__':
    main()
