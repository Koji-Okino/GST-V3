"""Rebuild the joint tests using the supplementary v3.121 coordinate model.
Keep full cubic products until the final coefficient comparison."""
from crosscheck121 import get, system, quadratic
from collections import Counter
from itertools import product, combinations
from math import gcd

def triple(mask,hidden):
    for t,x in zip(mask,hidden):
        if t<0:continue
        choices=[]
        for k in range(3):
            label=(k,x)
            if k==t:choices.append([{label:-1}])
            elif t!=3 and k==(t+1)%3:choices.append([{label:1,None:-2}])
            else:choices.append([{label:1},{None:2,label:-1}])
        yield from product(*choices)

def verify(w,d,mask,cert):
    hidden=[c for c in quadratic if c not in w.upper()]
    poles=[c for c in w.upper() if c in d]
    groups=[[],[],[]]
    for h,q in enumerate(poles):
        r=poles[(h+1)%3]
        anchor=w.upper().index(poles[(h+2)%3])
        for target,block in zip(groups,system(w,d,q,r,'sectors',mask)):
            target.extend((anchor,row) for row in block)
    groups[1].extend((None,row) for row in triple(mask,hidden))
    rows=sum(groups,[])
    poly=Counter()
    assert cert[0][0]<len(groups[0]) and gcd(*(v for i,v in cert))==1
    last=-1
    for i,v in cert:
        assert type(i)==type(v)==int and v!=0 and last<i<len(rows)
        assert v>0 or i>=len(groups[0])+len(groups[1])
        last=i
        anchor,row=rows[i]
        if anchor is None:
            for keys in product(*row):
                a,b,c=[f[k] for f,k in zip(row,keys)]
                poly[frozenset(keys)-{None}]+=v*a*b*c
            continue
        def convert(form,right):
            out=Counter()
            for key,coeff in form.items():
                h,x=key
                if x==anchor:
                    out[None]+=(-1 if right else 1)*coeff
                else:
                    out[key]+=coeff
                    if right:out[None]-=coeff*(9 if x=='total' else 2 if x in hidden else 1)
            return out
        for z,a,b in row:
            A=convert(a,False)
            B=convert(b,True)
            for x,y in product(A,B):
                poly[frozenset((x,y))-{None}]+=v*z*A[x]*B[y]
    for x in hidden:
        key=frozenset((j,x) for j in range(3))
        coeff=poly[key]
        # Subtract half the sum of the two cubic products
        # U0 U1 U2 + (U0-2)(U1-2)(U2-2).
        for n in range(4):
            for t in combinations(key,n):
                poly[frozenset(t)]-=coeff*((-2)**(3-n)//2 if n<3 else 1)
    assert not any(poly.values())

def main():
    count=assign=0
    left=set(map(tuple,get('three_left')))
    for i,w,d,leaves in get('cyclic122'):
        left.remove((i,w,d))
        n=len(set(quadratic)-set(w.upper()))
        for mask,cert in leaves:
            assert len(mask)==n and all(type(c)==int and c in range(-1,4) for c in mask)
            verify(w,d,mask,cert)
            count+=1
        for a in product(range(4),repeat=n):
            assert sum(all(m in (-1,k) for m,k in zip(mask,a)) for mask,cert in leaves)==1
            assign+=1
        print(i,w,d,len(leaves))
    print('Joint identities',count,'assignments',assign,'remaining',len(left))
    assert (count,assign,len(left))==(106,1600,11)

if __name__=='__main__':main()
