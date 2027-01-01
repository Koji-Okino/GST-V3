"""First differentiation cokernel by rational arithmetic in the node presentation.

Use GST v3.189, Theorem 3 and its proof for the algebra and the expected
source series. The target series comes from GST v3.203, (7).
All generator products with the earlier image bases are processed.
The target series is used only after computing the centered rank.
The candidate series is used solely after the calculation.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from math import comb, gcd, lcm
from functools import cache
from flint import fmpq as Q, nmod_mat, fmpz_mat

ONE = Q(1)
UNIT = {(0, 0): ONE}


def add(row, key, val):
    val = row.get(key, 0) + val
    if val:
        row[key] = val
    else:
        row.pop(key, None)


def integer(row):
    scale = lcm(*(int(x.q) for x in row.values()))
    return {k:int(scale*x) for k,x in row.items()}


def insert(pivots, row):
    """Extend a rational echelon basis by fraction-free elimination."""
    while row:
        key = min(row)
        if key not in pivots:
            pivots[key] = row
            return key
        pivot = pivots[key]
        u,v = pivot[key], row[key]
        d = gcd(u,v)
        u,v = u//d, v//d
        if u != 1:
            row = {k:u*x for k,x in row.items()}
        for k,x in pivot.items():
            add(row,k,-v*x)
        div = gcd(*row.values())
        if div > 1:
            row = {k:x//div for k,x in row.items()}
    return None


def basis2(h, w):
    # Number of partitions in a rectangle with two rows of length h.
    return max(0, min(h, w) - (w+1)//2 + 1)


def series(M, H, k):
    # B_q in weight k and E_1 in weight k-1.
    source = basis2(H, k) + basis2(H, k-M)
    source += sum(basis2(H-1, k-j) for j in range(3, M))
    w = k-1
    def pole(d):
        return max(0, w-d+1)
    mixed = sum(pole(d)-pole(d+1)+pole(d+2) for d in (0,M+H))
    mixed -= pole(M+1)+pole(H+1)
    target = mixed + basis2(H,w) - int(0<=w<=H) - int(2<=w<=H+1)
    return source, target


def calculate(M, H):
    q = M*H - 2*M - 3*H
    assert M >= 5 and H >= 4 and gcd(M,H)==1 and q > max(M,H)
    c, a = Q(M,H), Q(H,M)
    delta = (ONE, 1+c, (1+c)*(2+c)/2)
    # At each weight use b_1^r b_2^s e_j with r implicit; keys are (j,s).
    # e_0 = 1, e_j = integral_0^v t^(j-3) Delta(t) dt for 3 <= j <= M,
    # Delta(t) = b_2 + (1+c)b_1 t + (1+c)(2+c)t^2/2.
    # The derivative of e_i e_j expresses the product in this same basis.
    @cache
    def table(i,j):
        if not i or not j:
            return ((i+j,0,ONE),)
        return tuple((i+j-2+t, int(t==0), d*(ONE/(i-2+t)+ONE/(j-2+t)))
                     for t,d in enumerate(delta) if i+j-2+t<=M)

    def product(row, other, scale=ONE, constants=table):
        result = {}
        for (i,r), x in row.items():
            for (j,s), y in other.items():
                mult = scale*x*y
                for l,t,z in constants(i,j):
                    add(result, (l,r+s+t), mult*z)
        return result

    # One common multiplier clears every denominator in the product
    # table. Within a rank test a nonzero scalar on a whole row is harmless.
    scale = lcm(*(int(z.q) for i in range(3,M+1) for j in range(3,M+1)
                  for l,t,z in table(i,j)))
    @cache
    def integer_table(i,j):
        return tuple((l,t,int(scale*z)) for l,t,z in table(i,j))
    # Coefficients of E in the free module after killing b_{n>M}.
    b = [UNIT, UNIT, {(0,1):ONE}]
    # b_j = -c (-1)^(j-3) binom(c-1,j-3) e_j for j >= 3.
    factor = -c
    for j in range(3,M+1):
        b.append({(j,0):factor})
        factor *= (j-2-c)/(j-2)
    # Center the reversed polynomial by its mean -b_1/M. Powers of b_1
    # are implicit, so b_0 and b_1 have the same dictionary above.
    # Coefficients through min(M,H) suffice by taking a rational power.
    centered = {}
    for j in range(2,min(M,H)+1):
        row = {}
        for n in range(j+1):
            for key, val in b[n].items():
                add(row,key, val*comb(M-n,j-n)*Q(-1,M)**(j-n))
        centered[j] = integer(row)

    # Track w_n by logarithmic differentiation, their ideal, and the
    # centered subalgebra modulo it. Multiplication by b_1 preserves keys.
    w = [UNIT]
    ideal = {}
    fresh = [[]]
    image = [[integer(UNIT)]]
    dims = [1]
    defects = []
    for k in range(1,M+2*H+2):
        row = {}
        for j in range(1,min(k,M)+1):
            for key,x in product(b[j],w[k-j],((1+a)*j-k)/k).items():
                add(row,key,x)
        w.append(row)

        # Previous pivots multiplied by b_1 are already present. Only
        # fresh weight k-2 pivots need multiplication by b_2. Adjoin all
        # w_{k-j} e_j not obtained by those two multiplications.
        new = []
        for old in (fresh[k-2] if k >= 2 else []):
            key = insert(ideal,{(j,s+1):v for (j,s),v in old.items()})
            if key is not None:
                new.append(ideal[key])
        for j in [0]+list(range(3,min(M,k-H-1)+1)):
            if k-j>H:
                key = insert(ideal, integer(product({(j,0):ONE},w[k-j])))
                if key is not None:
                    new.append(ideal[key])
        fresh.append(new)

        size = sum((k-j)//2+1 for j in [0]+list(range(3,min(M,k)+1)))
        dim = size-len(ideal)
        dims.append(dim)

        # Exhaust the products even at weights of zero defect.
        # No claimed value of the rank or target is used to stop.
        keys = [(j,s) for j in [0]+list(range(3,min(M,k)+1))
                for s in range((k-j)//2+1)]
        assert len(keys) == size
        pool = list(ideal.values())
        for j, gen in centered.items():
            if j>k:
                break
            for old in image[k-j]:
                row = product(gen, old, 1, integer_table)
                if row:
                    div = gcd(*row.values())
                    pool.append({u:v//div for u,v in row.items()})

        # A prime selects independent rows, placing the ideal first.
        # A basis of the right kernel of this submatrix tests every
        # candidate row over Z, so no rank bound from E is used.
        rows = []
        if pool:
            prime = 1000003
            A = [[r.get(u,0) for u in keys] for r in pool]
            assert all(len(r) == sum(bool(v) for v in line)
                       for r,line in zip(pool,A))
            reduced, rank = nmod_mat([[v%prime for v in col]
                                     for col in zip(*A)],prime).rref()
            chosen = [next(j for j in range(len(pool)) if reduced[i,j])
                      for i in range(rank)]
            assert chosen[:len(ideal)] == list(range(len(ideal)))
            if rank < min(size,len(pool)):
                ker, nullity = fmpz_mat([A[i] for i in chosen]).nullspace()
                assert nullity == size-rank
                K = fmpz_mat([[ker[i,j] for j in range(nullity)] for i in range(size)])
                assert K.rank() == nullity and (fmpz_mat(A)*K).is_zero()
            rows = [pool[i] for i in chosen[len(ideal):]]
        image.append(rows)
        source, target = series(M,H,k)
        assert dim == source, (M,H,k,dim,source)
        assert dim - len(rows) >= target >= 0
        defects.append(dim-target-len(rows))

    assert sum(dims) == 2*comb(H+2,2)+(M-3)*comb(H+1,2)
    return dims, [len(rows) for rows in image], defects


def test(M,H):
    dims, images, obs = calculate(M,H)
    size = sum(dims)
    predicted = [0]*len(obs)
    for j in (6,8):
        for k in range(H-1):
            predicted[j+k] += 1
        predicted[j+4] += 1
    assert obs==predicted, (M,H,obs,predicted)
    assert sum(obs)==2*H
    assert size-2-(M-1)*comb(H+1,2)==sum(obs)
    return dims, images, obs


def main():
    bound = 80
    cases = sorted(((M-1)*(H-1), M, H)
                   for M in range(5, bound//3+2)
                   for H in range(4, bound//(M-1)+2)
                   if gcd(M,H)==1 and M*H-2*M-3*H>max(M,H))
    assert len(cases) == 56 and all(F <= bound for F,M,H in cases)
    extra = [(13,17), (17,13), (8,23), (5,37)]
    assert all((M-1)*(H-1)>bound for M,H in extra)
    print("M H q F dimB dimG dimQ B G Q (each vector starts in weight zero)")
    weights = 0
    beyond = 0
    for M,H in [(M,H) for F,M,H in cases] + extra:
        F = (M-1)*(H-1)
        q = M*H-2*M-3*H
        dims, images, obs = test(M,H)
        print(M,H,q,F,sum(dims),sum(images),sum(obs),
              "B",*dims,"G",*images,"Q",*obs,flush=True)
        weights += len(obs)
        beyond += int(F>50)
    print("F<=80, extra cases, F>50, output weights", len(cases), len(extra), beyond, weights)


if __name__ == "__main__":
    main()
