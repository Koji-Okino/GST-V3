"""Exact ranks for the dual rectangle basis and top coefficient injection."""
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq_mat

# Monomials in d_1,...,d_p are partitions of their weight.
@cache
def partitions(w,p):
    if w==0:return ((),)
    return tuple((k,)+r for k in range(1,min(w,p)+1)
                 for r in partitions(w-k,k))

def multiply(a,b):
    out={}
    for i,x in a.items():
        for j,y in b.items():
            idx=tuple(sorted(i+j,reverse=True))
            out[idx]=out.get(idx,0)+x*y
    return {k:v for k,v in out.items() if v}

def check(p,s,theta):
    # Direct binomial expansion of U(z)^theta using multinomial counts.
    from math import factorial,prod
    from collections import Counter
    H={}
    for r in range(1,s+p+1):
        H[r]={a:prod(theta-j for j in range(len(a)))/
              prod(factorial(k) for k in Counter(a).values())
              for a in partitions(r,p)}
    @cache
    def dual(a):
        if not a:return {():Q(1)}
        return multiply(H[a[0]],dual(a[1:]))
    # A representative of zero in the smaller rectangle is a
    # combination of d_p and H_{s+1},...,H_{s+p-1}. Check d_p H_s
    # directly modulo the target's defining relations.
    product=multiply({(p,):1},H[s])
    basis=partitions(p+s,p)
    rel=[multiply(H[r],{j:1}) for r in range(s+1,s+p+1)
         for j in partitions(p+s-r,p)]
    matrix=[[str(poly.get(a,0)) for a in basis] for poly in rel+[product]]
    assert fmpq_mat(matrix).rank()==fmpq_mat(matrix[:-1]).rank()
    dimensions=images=0
    for w in range(s*p+1):
        basis=partitions(w,p)
        def row(poly):
            return [str(poly.get(a,0)) for a in basis]
        rel=[row(multiply(H[r],{j:1}))
             for r in range(s+1,min(s+p,w)+1) for j in partitions(w-r,p)]
        def rank(rows):return fmpq_mat(rows).rank() if rows else 0
        d=rank(rel)
        all_parts=[a for a in partitions(w,s) if len(a)<=p]
        top_parts=[(s,)+a for a in partitions(w-s,s) if len(a)<p] if w>=s else []
        assert len(basis)-d==len(all_parts)
        assert rank(rel+[row(dual(a)) for a in all_parts])==len(basis)
        assert rank(rel+[row(dual(a)) for a in top_parts])==d+len(top_parts)
        dimensions+=len(all_parts)
        images+=len(top_parts)
    from math import comb
    assert dimensions==comb(s+p,p) and images==comb(s+p-1,p-1)
    return dimensions,images,s*p+1

if __name__=='__main__':
    for e,m in [(7,11),(8,13),(13,211)]:
        records=[check(p,s,Q(e,m)) for p in range(1,5) for s in range(1,5)]
        dims,imgs,weights=map(sum,zip(*records))
        print(e,m,'rectangles',len(records),'weights',weights,
              'dual basis',dims,'injection images',imgs)
