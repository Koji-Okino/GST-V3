"""Rational rectangular reductions on the first two means and a full binary example."""
from functools import cache
from math import comb, factorial, gcd, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as Q, fmpq_mat


def reduced(rows):
    if not rows:
        return []
    matrix,rank=fmpq_mat(rows).rref()
    return matrix.tolist()[:rank]


def kernel(rows,n):
    rows=reduced(rows)
    pivots=[next(j for j,v in enumerate(row) if v) for row in rows]
    out=[]
    for j in range(n):
        if j in pivots:
            continue
        v=[0]*n
        v[j]=1
        for row,k in zip(rows,pivots):
            v[k]=-row[j]
        out.append(v)
    return out


@cache
def monomials(size,w):
    # Exponents in the signed elementary coefficients of U(z).
    if not size:
        return [()] if w==0 else []
    return [a+(j,) for j in range(w//size+1)
            for a in monomials(size-1,w-j*size)]


@cache
def tail(size,num,den,w):
    # [z^w] U(z)^(num/den) by the multinomial formula.
    theta=Q(num,den)
    return [(a,prod(theta-j for j in range(sum(a)))/prod(map(factorial,a)))
            for a in monomials(size,w)]


@cache
def block(size,width,num,den,w,full):
    # Row space of the images of (P_1/den)^(w-2j) (P_2/den)^j.
    exps=monomials(size,w)
    if not exps:
        return []
    positions={a:j for j,a in enumerate(exps)}
    rel=[]
    for t in range(width+1,min(w,width+size)+1):
        for b in monomials(size,w-t):
            row=[0]*len(exps)
            for a,v in tail(size,num,den,t):
                row[positions[tuple(x+y for x,y in zip(a,b))]]=v
            rel.append(row)
    # Duals of the quotient in this weight, without a top-degree cutoff.
    duals=kernel(rel,len(exps))
    if w==0:
        return [[1]]
    images=[]
    for j in range(1+(w//2 if full else min(w//2,1))):
        col=[]
        for k in range(j+1 if size>=2 else 1):
            # P_1=-d_1 and P_2=d_1^2-2d_2.
            a=((w-2*k,k)+(0,)*size)[:size]
            col.append((positions[a],Q((-1)**w*comb(j,k)*(-2)**k,den**(w-j))))
        images.append(col)
    return reduced([[sum(row[l]*v for l,v in col) for col in images] for row in duals])


@cache
def tensor(e,m,I,J,w,full=False):
    rows=[]
    for t in range(w+1):
        U=block(I,e-J,e,m,t,full)
        V=block(J,m-I,m,e,w-t,full)
        for u in U:
            for v in V:
                row=[]
                for b in range(1+(w//2 if full else min(w//2,1))):
                    row.append(sum(comb(b,c)*comb(w-2*b,t-2*c)*u[c]*v[b-c]
                                   for c in range(b+1) if 0<=t-2*c<=w-2*b))
                rows.append(row)
    return reduced(rows)


def predicted(e,m,I,J,w):
    A,B=I*(e-J),J*(m-I)
    s=A+B
    if s<w:
        return []
    f=e*m-e-m
    c=Q((f+e*I-m*J)*A+(f+m*J-e*I)*B,s*(s-1))
    rows=[[1,c]]
    if (I*J and w<s) or (not I*J and I+J>=2 and w<=s-2):
        rows.append([0,1])
    return rows


def slices():
    cases=weights=targets=0
    index_pairs=set()
    counts=[0,0,0]
    for m in range(5,14):
        for e in range(4,m):
            if gcd(e,m)!=1:
                continue
            for i in range(1,4):
                for j in range(1,4):
                    r=i*e+j*m
                    if e*m-e-m-r<=m or (r>32 and (e,m,i,j)!=(6,13,1,3)):
                        continue
                    cases+=1
                    index_pairs.add((i,j))
                    for w in range(2,r+1):
                        lhs=[]
                        rhs=[]
                        for I in range(i+1):
                            for J in range(j+1):
                                a=tensor(e,m,I,J,w)
                                b=predicted(e,m,I,J,w)
                                assert a==reduced(b),(e,m,I,J,w,a,b)
                                lhs.extend(a)
                                rhs.extend(b)
                                targets+=1
                        assert kernel(lhs,2)==kernel(rhs,2)
                        rank=len(reduced(lhs))
                        if (e,m,i,j,w)==(6,13,1,3,39):
                            assert rank==2 and j*m==r-2*i*j
                        counts[rank]+=1
                        weights+=1
            tensor.cache_clear()
            block.cache_clear()
    assert (cases,weights,targets)==(81,1842,10880)
    assert counts==[294,80,1468]
    print('Mixed inputs, joint weights, individual targets:',cases,weights,targets)
    print('Index pairs:',sorted(index_pairs))
    print('Joint ranks zero, one, two:',*counts)


@cache
def partitions(n,start=1):
    if n==0:
        return [()]
    return [(a,)+p for a in range(start,n+1) for p in partitions(n-a,a)]


def example():
    e,m,i,j=5,7,1,1
    r=i*e+j*m
    @cache
    def moment(t):
        # Basic complementary moments in m M_l from [v3.184, (9)].
        if not t:
            return 1
        n,B=t[0]-1,t[1:]
        if n==0:
            return m*(r-sum(B))*moment(B)
        def f(x):
            return moment(tuple(sorted(x)))
        return ((e*m+r-n*(e+m))*f(B+(n,))
                +e*sum(f(B+(k,n-k)) for k in range(1,n))
                -m*sum(k*f(B[:l]+B[l+1:]+(k+n,)) for l,k in enumerate(B)))

    def pairing(w):
        return [[Q(moment(tuple(sorted((1,)*(w-2*b)+(2,)*b+u))),m**(w-b))
                 for b in range(1+w//2)] for u in partitions(r-w)]

    def joint(w):
        return [row for I in range(i+1) for J in range(j+1)
                for row in tensor(e,m,I,J,w,True)]

    def graded(name,test):
        # Columns indexed by b in x^(w-2b)y^b. Compute I/(x,y)I.
        ranks=[]
        gens={}
        kernels={-2:[],-1:[]}
        for w in range(r+3):
            width=1+w//2
            rows=test(w)
            K=kernels[w]=kernel(rows,width)
            ranks.append(width-len(K))
            lower=[v+[0]*(width-len(v)) for v in kernels[w-1]]
            lower+=[[0]+v for v in kernels[w-2]]
            assert len(reduced(lower+K))==len(K)
            new=len(K)-len(reduced(lower))
            if new:
                gens[w]=new
        assert ranks[-2:]==[0,0]
        print(name,'ranks in weights 0 through 14:',*ranks)
        print(name,'generator weights and multiplicities:',sorted(gens.items()))
        return ranks,gens,kernels
    a,g,K=graded('Tensor',joint)
    b,h,U=graded('Multiplier',pairing)
    assert a==[1,1,2,2,3,3,4,4,3,2,1,0,0,0,0] and g=={8:2,9:1}
    assert b==[1,1,2,2,3,3,4,4,4,3,2,1,1,0,0] and h=={8:1,9:1,10:1}
    for w in range(r+3):
        assert len(reduced(U[w]+K[w]))==len(K[w])


if __name__=='__main__':
    slices()
    example()
