"""Direct graded multiplier kernels and first syzygies in the centered ring."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, factorial, gcd, prod
from flint import fmpq as Q


def add(row, scale, other):
    for col, a in other.items():
        val = row.get(col, 0)+scale*a
        if val:
            row[col] = val
        else:
            row.pop(col, None)


def elimination(pairs):
    """Echelonize a sequence of (preimage, image), returning all dependencies."""
    pivots, kernel = {}, []
    for tag, image in pairs:
        while image:
            i = min(image)
            c = image[i]
            if i not in pivots:
                pivots[i] = ({j:v/c for j,v in tag.items()},
                             {j:v/c for j,v in image.items()})
                break
            other, row = pivots[i]
            add(image,-c,row)
            add(tag,-c,other)
        else:
            kernel.append(tag)
    return pivots, kernel


def rank(rows):
    return len(elimination(({},row.copy()) for row in rows)[0])


def times(a,b):
    return tuple(sorted(a+b))


@cache
def monos(e,w):
    if w == 0:
        return ((),)
    if w < 2 or e < 2:
        return ()
    return monos(e-1,w)+tuple(a+(e,) for a in monos(e,w-e))


@cache
def coefficient(e,u,w):
    """Weight w of W^(u/e) in the expansion at infinity, by multinomials."""
    row = {}
    for a in monos(e,w):
        c = Q(prod(u-j*e for j in range(len(a))),
              e**len(a)*prod(factorial(t) for t in Counter(a).values()))
        if c:
            row[a] = c
    return row


def test(e,m,H,M,p,mixed=False):
    f = e*m-e-m
    r = e+m if mixed else p*H
    q = f-r
    L,U = min(M,H+p),max(M,H+p)
    I = list(range(p+1,L+1))
    expected = Counter(i+j for i,j in combinations(I,2))
    expected.update(range(U+1,H+M))
    # Each coefficient monomial a represents x_a T^(w-sum(a)) at weight w.
    # In a free module an extra index is the shift of the basis element.
    @cache
    def relations(w):
        rows = [({}, {times(b,a):c for a,c in coefficient(e,m,m+j).items()})
                for j in range(1,e) for b in monos(e,w-m-j)]
        return elimination(rows)[0]

    @cache
    def normal(a):
        pivots = relations(sum(a))
        if a not in pivots:
            return {a:Q(1)}
        row = {}
        for b,c in pivots[a][1].items():
            if b != a:
                add(row,-c,normal(b))
        return row

    @cache
    def basis(w):
        return [a for n in range(w+1) for a in monos(e,n) if a not in relations(n)]

    def multiply(a,poly):
        row = {}
        for b,c in poly.items():
            add(row,c,normal(times(a,b)))
        return row

    def lift(v,j):
        # j=1 means T, j>=2 means the corresponding centered variable.
        image = {}
        for (i,a),c in v.items():
            for b,t in normal(a if j==1 else times(a,(j,))).items():
                add(image,c*t,{(i,b):1})
        return image

    def negative(a,w):
        # Weight f+1 is the top of A. Check every potentially nonzero term.
        row = {}
        for h in range(1,r-w+2):
            poly = coefficient(e,q,q+w+h-sum(a))
            row.update({(h,b):c for b,c in multiply(a,poly).items()})
        return row

    if mixed:
        observed = Counter()
        kernels = {}
        length = 0
        # For w>r+e the entire component is generated from weights above r.
        for w in range(r+e+1):
            piv,ker = elimination(({(0,a):Q(1)},negative(a,w)) for a in basis(w))
            lower = [lift(v,j) for j in range(1,e+1) for v in kernels.get(w-j,())]
            delta = len(ker)-rank(lower)
            assert delta >= 0
            if delta:
                observed[w] = delta
            kernels[w] = ker
            # P has dimension w in positive weight, 1 in weight zero.
            def P(t):
                return 0 if t < 0 else max(1,t)
            assert len(piv) == P(w)+P(w-r)-max(0,w-e)-max(0,w-m)
            length += len(piv)
        assert observed == Counter([*range(4,e+3),6]) and length == e*m+2
        return q,r+e+1,sum(observed.values()),length

    # d_i from shifting W^(M/e), without any relations in the auxiliary D.
    d = {i:{a:comb(M-j,i-j)*c for j in range(i+1)
            for a,c in coefficient(e,M,j).items()} for i in I}

    kernels = [{},{}]
    observed = [Counter(),Counter()]
    # Hilbert series predicted for R/I.
    B = [1]+[0]*r
    for i in range(1,p+1):
        for a in range(i,r+1):
            B[a] += B[a-i]
        for a in range(r,H+i-1,-1):
            B[a] -= B[a-H-i]
    stop = max(r+e, max(expected))
    for w in range(stop+1):
        cols = {a:negative(a,w) for a in basis(w)}
        piv,ker = elimination(( {(0,a):Q(1)}, col.copy()) for a,col in cols.items())
        assert len(piv) == (B[w] if w<=r else 0)
        products = {(i,a):multiply(a,d[i]) for i in I for a in basis(w-i)}
        for product in products.values():
            test_row = {}
            for a,c in product.items():
                add(test_row,c,cols[a])
            assert not test_row
        gens,syz = elimination(( {ia:Q(1)},v) for ia,v in products.items())
        assert len(gens) == len(ker)
        for j,kernel in enumerate((ker,syz)):
            lower = [lift(v,i) for i in range(1,e+1)
                     for v in kernels[j].get(w-i,())]
            delta = len(kernel)-rank(lower)
            assert delta >= 0
            if delta:
                observed[j][w] = delta
            kernels[j][w] = kernel
    assert observed == [Counter(I),expected], (e,m,q,observed)
    assert sum(B) == comb(H+p,p)
    return q,stop+1,len(I),sum(expected.values()),sum(B)


def main():
    counts = []
    print("e m H M p q weights generators relations length")
    for e in range(2,5):
        for m in range(e+1,8):
            if gcd(e,m) != 1:
                continue
            for H,M in [(e,m),(m,e)]:
                for p in range(0 if H==e else 1,M-1):
                    if p*H >= e*m-e-m:
                        continue
                    data = test(e,m,H,M,p)
                    print(e,m,H,M,p,*data)
                    counts.append(data)
    assert len(counts) == 30 and sum(v[1] for v in counts) == 319
    print("Cases, graded checks, generators, first relations:",
          len(counts),*(sum(v[i] for v in counts) for i in (1,2,3)))
    print("Centered kernels, Hilbert coefficients and first relations PASS")


    mixed = []
    print("Mixed r=e+m: e m q weights generators length")
    for e in range(3,6):
        for m in range(e+1,10):
            if gcd(e,m)==1 and e*m>2*(e+m):
                data = test(e,m,e,m,0,mixed=True)
                print(e,m,*data)
                mixed.append(data)
    print("Mixed cases, graded checks, generators:",
          len(mixed),*(sum(v[i] for v in mixed) for i in (1,2)))


if __name__ == "__main__":
    main()
