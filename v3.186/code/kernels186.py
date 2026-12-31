"""Verify the two moment kernels in the power-sum basis, over Q.

The moment operator uses the scaling of weight185.py. No ranks or
coefficients are read from the previous output. We construct the pure
kernel generators in the free algebra before imposing either kernel.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from math import factorial, gcd, prod
from collections import Counter
from flint import fmpz_mat

@cache
def parts(w, hi):
    if w == 0:
        return ((),)
    return tuple((i,)+p for i in range(1, min(w,hi)+1) for p in parts(w-i,i))


def join(*words):
    return tuple(sorted(sum(words, ()), reverse=True))


@cache
def action(word):
    # Apply (5) to all factors, including ordered pairs for second derivatives.
    terms = {}
    def add(key, fixed=0, r=0, N=0, s=0):
        prev = terms.get(key, (0,0,0,0))
        terms[key] = tuple(i+j for i,j in zip(prev,(fixed,r,N,s)))
    for i,h in enumerate(word):
        rest = word[:i]+word[i+1:]
        if h == 1:
            add(rest, r=1)
        else:
            add(join(rest,(h-1,)),r=h,N=h,s=-h*(h-1))
            for j in range(1,h-1):
                add(join(rest,(j,h-1-j)),N=h)
        for i2,t in enumerate(rest):
            add(join(rest[:i2],rest[i2+1:],(h+t-1,)),fixed=-h*t)
    return tuple((key,*value) for key,value in terms.items())


def moments(e,m,r,n,labels):
    f = {():1}
    for w in range(1,2*n+1):
        for word in parts(w,w):
            total = sum(f[p]*(c+a*r+b*e*m+d*(e+m)) for p,c,a,b,d in action(word))
            f[word], rem = divmod(total,w)
            assert not rem
    return fmpz_mat([[f[join(p,v)] for p in labels] for v in labels])


@cache
def relation(h,j):
    # In variables X^(i-1) p_i = X^i M_i the two pure substitutions
    # kill j! [z^j] exp(-h sum_i X^i M_i z^i / i) for j > h.
    out = {}
    for p in parts(j,j):
        z = prod(i**a*factorial(a) for i,a in Counter(p).items())
        out[p] = (factorial(j)//z)*(-h)**len(p)
    return out


def verify(e,m,n,lo,r=None):
    d = gcd(e,m)
    assert all((i*m//d+1)*((d-i)*e//d+1)>n for i in range(1,d))
    words = [p for w in range(n+1) for p in parts(w,w)]
    rows = []
    for h in (e,m):
        for j in range(h+1,n+1):
            for v in words:
                if sum(v)+j>n:
                    break
                row = {join(p,v):c for p,c in relation(h,j).items()}
                rows.append([row.get(p,0) for p in words])
    matrices = [moments(e,m,y,n,words) for y in ([-1] if r is None else [-1,r])]
    if rows:
        for mat in matrices:
            assert (fmpz_mat(rows)*mat).is_zero()
    drops = []
    for w in range(lo,n+1):
        l = sum(sum(p)<=w for p in words)
        relations = fmpz_mat([row[:l] for row in rows]).rank() if rows else 0
        ranks = [fmpz_mat([v[:l] for v in mat.tolist()[:l]]).rank() for mat in matrices]
        assert ranks[0]+relations == l
        drops.append(ranks[0]-ranks[-1])
    return drops


def main():
    count = 0
    for line in (Path(__file__).resolve().parents[1]/'data/moments185.log').read_text().splitlines():
        if not line or not line[0].isdigit():
            continue
        e,m,q,d,A,B,k,r,*_ = map(int,line.split())
        if k > 8:
            continue
        assert r == e*m-e-m-q
        extra = (d==2 and abs(e*A-m*B)==d)
        assert verify(e,m,k+1,k-1,r) == [0,1,3+int(extra)]
        count += 1
    assert count==294
    print("Power sums and full operator: 294 triples, three cutoffs, two parameter values PASS")
    # Both factors of J_n(X) vanish, with noncoprime generators.
    total = 0
    for e,m,n in [(4,6,10),(6,8,10),(6,9,10),(4,8,10),(3,6,8)]:
        verify(e,m,n,m+1)
        total += n-m
    print("Additional noncoprime intersections with both pure kernels nonzero:",total,"PASS")


if __name__ == "__main__":
    main()
