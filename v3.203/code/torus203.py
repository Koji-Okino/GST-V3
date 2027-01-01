"""Stable-word count via the finite lattice quotient.

The coefficient recurrence and the direct cyclic matrix determinant use
different arithmetic. Signed base-K extraction of the latter is exact.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from itertools import combinations
from math import comb, gcd
from fractions import Fraction
from functools import cache
from flint import fmpz, fmpz_mat


def lattice_count(M, H, i, j):
    D = M*H - i*M - j*H
    assert D > M+H and gcd(M,H) == 1
    # Nonzero lattice vectors in the target rectangle.
    terms = [(x,y,comb(x+y,x)) for x in range(M+1) for y in range(H+1)
             if x+y and (H*x-M*y) % D == 0]

    @cache
    def coeff(a,b):
        if a+b == 0:
            return 1
        # Euler derivative of the logarithmic expansion.
        val = -D*sum(c*coeff(a-x,b-y) for x,y,c in terms if x <= a and y <= b)
        assert val % (a+b) == 0
        return val//(a+b)

    target = coeff(M,H)
    coeff.cache_clear()
    assert target < 0 and target % D == 0
    return -target//D


def encoded_determinant(M,H,i,j):
    D = M*H - i*M - j*H
    assert D > M+H
    # Entries are 1, -X, -Y or zero. Each coefficient has absolute
    # value at most 3^D. Distinct monomials have distinct digit positions
    # because their individual degrees are <= D. Choosing K>2*3^D means
    # the lower-order signed digits contribute strictly less than half a
    # unit at the target digit, so rounding and centering recover it.
    K = fmpz(1) << (2*D+2)
    Y = K**(D+1)
    mat = fmpz_mat(D,D)
    for r in range(D):
        mat[r,r] = 1
        mat[r,(r+H)%D] = -K
        mat[r,(r-M)%D] = -Y
    scale = K**(M+(D+1)*H)
    k = ((mat.det()+scale//2)//scale) % K
    if k > K//2:
        k -= K
    assert -3**D <= k < 0 and k % D == 0
    return int(-k//D)


def weight(a,b):
    return Fraction(comb(a+b,a),a+b)


def pair_count(M,H,i,j):
    D = M*H - i*M - j*H
    u,v = M-2*j,H-2*i
    assert min(u,v)>0
    last = min(j//u,i//v)
    drop = [D*weight(M-j+k*u,i-k*v)*weight(j-k*u,H-i+k*v)
            for k in range(last+1)]
    assert sum(drop).denominator == 1
    assert drop[0] == Fraction(D*comb(M+i-j-1,i-1)*comb(H+j-i-1,j-1),i*j)
    assert (last == 0) == (M > 3*j or H > 3*i)
    return int(weight(M,H)-sum(drop)),last


def gap_lists(M,H,i,j):
    """All gap lists with a distinguished bar, directly by separators."""
    total = stable = 0
    for cuts in combinations(range(1,M+H),H-1):
        p = (0,)+cuts+(M+H,)
        # The i+1 gaps between bars contain the intervening i bars.
        p += tuple(M+H+x for x in cuts[:i])
        total += 1
        stable += all(p[b+i+1]-p[b] <= M+i-j for b in range(H))
    assert total == comb(M+H-1,H-1) and stable % H == 0
    return total//H,stable//H


def cases(bound):
    for M in range(2,bound+2):
        for H in range(M+1,bound//(M-1)+2):
            if gcd(M,H) > 1:
                continue
            for i in range(1,H-1):
                for j in range(1,M-1):
                    if M*H-(i+1)*M-(j+1)*H > H:
                        yield M,H,i,j


def gap_poset_count(M, H, q):
    """Normalize the minimum to zero. Count upper sets among the gaps."""
    # Every integer >= F belongs to <M,H>. Build <M,H,q> below F.
    F = (M-1)*(H-1)
    reach = [True] + [False]*(F-1)
    for t in range(1,F):
        reach[t] = any(t >= d and reach[t-d] for d in (M,H,q))
    gaps = [t for t in range(F) if not reach[t]]
    up, down = [], []
    for u in gaps:
        up.append(sum(1 << j for j,v in enumerate(gaps) if v >= u and reach[v-u]))
        down.append(sum(1 << j for j,v in enumerate(gaps) if v <= u and reach[u-v]))

    @cache
    def count(mask):
        if not mask:
            return 1
        # Including u forces all successors. Excluding it removes all predecessors.
        bit = mask & -mask
        j = bit.bit_length()-1
        return count(mask & ~up[j]) + count(mask & ~down[j])

    answer = count((1 << len(gaps))-1)
    count.cache_clear()
    return answer


def main():
    posets = poset_total = 0
    simple = corrected = other = 0
    small = small_total = small_orbits = 0
    max_last = 0
    for M,H,i,j in cases(300):
        L = lattice_count(M,H,i,j)
        assert L == lattice_count(H,M,j,i)
        if (M-1)*(H-1) <= 128:
            q = M*H-(i+1)*M-(j+1)*H
            result = gap_poset_count(M,H,q)
            assert result == L, (M,H,q,result,L)
            posets += 1
            poset_total += result
        if (M-1)*(H-1) <= 54:
            total, stable = gap_lists(M,H,i,j)
            assert stable == L
            small_orbits += total
            small += 1
            small_total += L
        if M > 2*j and H > 2*i:
            predicted,last = pair_count(M,H,i,j)
            assert L == predicted
            max_last = max(max_last,last)
            simple += int(last==0)
            corrected += int(last>0)
        else:
            other += 1
    assert (small,small_orbits,small_total) == (66,32919,21017)
    assert (simple,corrected,other,max_last) == (7431,166,1600,2)
    print("F<=54 cases, orbits, stable",small,small_orbits,small_total)
    print("F<=300 cases, one pair, several pairs, outside, max k",
          simple+corrected+other,simple,corrected,other,max_last)
    assert (posets,poset_total) == (921,15574949)
    print("F<=128 gap posets, stable",posets,poset_total)
    print("Direct determinant: M H i j D L")
    tests = [(5,6,1,1),(6,7,1,2),(6,7,2,1),(7,8,2,2),
             (9,14,5,3),(6,13,1,3),(8,9,1,4),(9,10,1,5),(7,15,1,4)]
    for args in tests:
        M,H,i,j = args
        D = M*H-i*M-j*H
        L = lattice_count(*args)
        assert L == encoded_determinant(*args)
        assert L == gap_lists(H,M,j,i)[1]
        print(*args,D,L)


if __name__ == "__main__":
    main()
