"""Supplementary check of the visible-mark tests in pure Python.
Use the v3.120 pair system. Determine signs from the quotient evaluated
at visible marks, with the leading coefficient normalized to one.
"""
from itertools import pairwise, product
from math import gcd
from three121 import read
from double119 import contrasts
from four120 import pair_system


def chart(w,d,q,r,marks,hidden):
    """Recover linear bounds and individual residual quadratics."""
    n=len(w)
    k=w.upper().index(q)
    path=(w+w.swapcase())[k:k+n+1]
    slots=[(k+j)%n for j in range(n+1)]
    origin=path.upper().index(r)
    m=len(marks)+len(hidden)+1
    X=[tuple(int(i==j) for i in marks)+(0,)*(len(hidden)+1) for j in slots]
    def sub(a,b):return tuple(i-j for i,j in zip(a,b))
    strict={sub(a,b) for a,b in pairwise(X[1:n])}
    quadratics=[]
    for f,t in contrasts:
        if not f[q]:continue
        # The monic residual starts with sign (-1)^t on the left.
        # Divide the sign of the contrast by the accumulated invisible signs.
        lead=1 if f[path[0]]>0 else -1
        factor=lead*(-1)**t
        signs={}
        z=[0]*(m-1)+[1]
        for j,c in enumerate(path):
            if f[c]:
                signs[j]=factor*(1 if f[c]>0 else -1)
            else:
                multiplicity=2 if c.upper() in d else 1
                factor*=(-1)**multiplicity
                if slots[j] in marks:z[marks.index(slots[j])]-=multiplicity
        assert signs[0]==(-1)**t and signs[n]==1
        for j,c in enumerate(hidden):
            if not f[c]:z[len(marks)+j]-=1
        z=tuple(z)
        gaps=[(a,b) for a,b in pairwise(signs) if signs[a]!=signs[b]]
        assert len(gaps)<=t and (t-len(gaps))%2==0
        if t==2 and origin in signs:
            # The product is the value at zero. Read each monic value sign
            # directly, without counting forced intervals up to the mark.
            rel={slots[j]:signs[j]*(-1 if j<origin else 1)
                 for j in signs if j not in (0,n,origin)}
            sign_y=None
            if len(gaps)==2 and signs[origin]==1:
                before=all(b<=origin for a,b in gaps)
                after=all(a>=origin for a,b in gaps)
                assert before!=after
                sign_y=1 if before else -1
            quadratics.append((z,signs[origin],rel,sign_y))
        if t>0 and len(gaps)==t:
            for j,inf in ((0,0),(1,n)):
                if all(g[j]!=inf for g in gaps):
                    bound=tuple(sum(X[g[j]][a] for g in gaps) for a in range(m))
                    strict.add(sub(bound,z) if j==0 else sub(z,bound))
    return sorted(strict),quadratics


def reconstruct(w,d,q,r):
    marks=[j for j,c in enumerate(w.upper()) if c not in (q,r)]
    hidden=[c for c in 'FHIJLNO' if c not in w.upper()]
    m=len(marks)+len(hidden)+1
    unit=[tuple(int(i==j) for j in range(m)) for i in range(m)]
    X,quadratics=chart(w,d,q,r,marks,hidden)
    Y,_=chart(w,d,r,q,marks,hidden)
    strict,weak,equal=pair_system(w,d,q,r)
    assert len(strict)==len(X)*len(Y)+len(hidden)
    def outer(a,b):return tuple(i*j for i in a for j in b)
    assert strict[:len(X)*len(Y)]==[outer(x,y) for x in X for y in Y]
    def scaled(k,row):return tuple(k*v for v in row)
    branches=[]
    pos=w.upper().index(q)
    zero=(w.upper().index(r)-pos)%len(w)
    real_sign={j:-1 if (j-pos)%len(w)<zero else 1 for j in marks}
    additions=[(unit[len(marks)+j],1,real_sign,None) for j in range(len(hidden))]
    for z,p,rel,sign_y in additions+quadratics:
        # At a real mark x, with y=-1/x and V=-U/product,
        # xV + Uy - UV = V (x^2 - Ux + product) / x.
        evals=[]
        for i,j in enumerate(marks):
            if j not in rel:continue
            e=unit[i]
            row=tuple(e[a]*z[b]+z[a]*(e[b]-z[b]) for a in range(m) for b in range(m))
            evals.append(scaled(rel[j],row))
        if sign_y is not None:
            strict.append(tuple(4*a-b for a,b in zip(outer(unit[0],unit[0]),outer(z,z))))
            strict.extend(scaled(sign_y,e) for e in evals)
        else:
            # Encode the weak sign U >= 0. The opposite case negates every row.
            rows=[scaled(-1,outer(z,y)) for y in Y]
            rows.extend(scaled(p,outer(x,z)) for x in X)
            rows.extend(scaled(-p,e) for e in evals)
            branches.append(rows)
    return strict,weak,equal,branches


def main():
    left=set(map(tuple,read('three_left')))
    assert len(left)==18
    for i,w,d,_ in read('cyclic122'):left.remove((i,w,d))
    assert len(left)==11
    count=cases=peak=0
    for i,w,d,q,r,leaves in read('values122'):
        left.remove((i,w,d))
        assert q!=r and len(q)==len(r)==1 and q in d and r in d
        S,W,E,branches=reconstruct(w,d,q,r)
        n=len(branches)
        for mask,cert in leaves:
            assert len(mask)==n and all(type(k)==int and k in (-1,0,1) for k in mask)
            assert cert and cert[0][0]<len(S) and gcd(*(v for j,v in cert))==1
            rows=[(1,row) for row in S+W]
            for bit,group in zip(mask,branches):
                if bit!=-1:rows.extend((1-2*bit,row) for row in group)
            stop=len(rows)
            rows.extend((1,row) for row in E)
            prev=-1
            result=[0]*len(S[0])
            for idx,val in cert:
                assert type(idx)==type(val)==int and prev<idx<len(rows) and val
                assert idx>=stop or val>0
                prev=idx
                peak=max(peak,abs(val))
                sign,row=rows[idx]
                for j,x in enumerate(row):result[j]+=sign*val*x
            assert not any(result)
            count+=1
        for actual in product((0,1),repeat=n):
            assert sum(all(m in (-1,b) for m,b in zip(mask,actual)) for mask,_ in leaves)==1
            cases+=1
        print(i,w,d,q+r,'identities',len(leaves),'assignments',2**n)
    assert (count,cases,peak,len(left))==(26,512,502872,6)
    print('Value identities',count,'assignments',cases,'largest multiplier',peak)
    for item in sorted(left):print(*item)


if __name__=='__main__':main()
