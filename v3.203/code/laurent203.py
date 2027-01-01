"""Penultimate differentiation by integer Laurent matrices.

All coprime pairs e<m with F=(e-1)(m-1)<=50 and all i,j>=1 with
r=i+j>=3, q=em-e-m-ie-jm>m. We take M=e, H=m in that order.
Compute every factor of J_c, c=r-2 and r-1, including redundant ones.

E and G are the series of E_{r-2} and its centered image. H is the
series of E_{r-1}. Q is the one-step series of J_{r-1}/partial J_{r-2},
not the series of an iterated derivative. Each list starts at weight 0.
E and G end at w=L=f-min(v) over the source gaps. H and Q end
at L-1, with trailing zeros retained. The first-residue pairing is zero
for larger weights on the gap branches. Semigroup exponents have no tail.
All remaining derivative targets then have primitives.

This adapts the direct Laurent computation of GST v3.202, terminal202.py.
We compute a socle functional from defining relations. Multiplication
by every complementary monomial followed by the first residue and this
functional detects membership by the socle pairing. In the smaller grid
F<=36, also compute all negative coefficients in their separate quotient
spaces and differentiate the actual joint kernel. The two tests share
the Laurent expansion, coefficient ring and socle bound.

A separate exploratory check at r=3 uses I(q) as the source, reusing
the same ranks. Its vector is the first cokernel, not the one in (7).
This finite comparison is not a general proof.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from math import comb, factorial, gcd, lcm, prod
from flint import fmpz_mat, nmod_mat

if not __debug__:
    raise RuntimeError('Please enable Python assertions.')


def rank(rows):
    return fmpz_mat(rows).rank() if rows and rows[0] else 0


def trial(e, m, cases, first):
    f = e*m-e-m
    F = f+1

    @cache
    def mons(d, low=2):
        # x_2,...,x_e have weights 2,...,e. In particular A_1=0.
        if d == 0:
            return ((),)
        return tuple((k,)+a for k in range(low, min(d,e)+1)
                     for a in mons(d-k,k))

    @cache
    def ambient(w):
        # The missing weight is the T exponent. The T^0 columns come last.
        return tuple(a for d in range(w+1) for a in mons(d))

    @cache
    def series(v,k):
        # [T^(v-k)] W^(v/e), scaled by e^h h!, h=floor(F/2).
        # One scale for the whole pairing, independent of the T exponent.
        h = F//2
        assert 0 <= k <= F
        def coeff(a):
            c = factorial(h)//prod(factorial(t) for t in Counter(a).values())
            return c * e**(h-len(a)) * prod(v-e*z for z in range(len(a)))
        return tuple((a,coeff(a)) for a in mons(k))

    def relations(w):
        # All monomial multiples of the m-tail generators in weight w.
        cols = {a:h for h,a in enumerate(mons(w))}
        rows = []
        for k in range(m+1, min(m+e-1,w)+1):
            basic = series(m,k)
            scale = gcd(*(c for a,c in basic))
            for b in mons(w-k):
                row = {cols[tuple(sorted(a+b))]:c//scale for a,c in basic}
                rows.append(row)
        return cols, rows

    def socle():
        cols, rows = relations(F)
        size = len(cols)
        # Select independent rows modulo a prime. No final dimension or
        # membership decision uses modular rank alone.
        p = 1000003
        mat = nmod_mat(size, len(rows), p)
        for j,row in enumerate(rows):
            for i,c in row.items():
                mat[i,j] = c % p
        _, r = mat.rref(inplace=True)
        assert r == size-1
        square, rhs = fmpz_mat(size,size), fmpz_mat(size,1)
        j = 0
        for i in range(r):
            while not mat[i,j]:
                j += 1
            for k,c in rows[j].items():
                square[i,k] = c
            j += 1
        square[r,0] = rhs[r,0] = 1
        vec = square.solve(rhs).entries()
        den = lcm(*(c.denominator for c in vec))
        ints = [int(c*den) for c in vec]
        assert ints[0] == den > 0
        assert all(sum(c*ints[k] for k,c in row.items()) == 0 for row in rows)
        return {a:ints[k] for a,k in cols.items()}

    tau = socle()

    @cache
    def value(v,a):
        # First residue in total source weight f-v with x-monomial a.
        return sum(c*tau[tuple(sorted(a+b))] for b,c in series(v,F-sum(a)))

    @cache
    def pair_rows(v,w):
        return [[value(v,tuple(sorted(a+b))) for a in ambient(w)]
                for b in ambient(f-v-w)]

    @cache
    def annihilator(d):
        cols, rows = relations(d)
        rel = fmpz_mat(len(rows),len(cols))
        for i,row in enumerate(rows):
            for k,c in row.items():
                rel[i,k] = c
        ker, nullity = rel.nullspace()
        # Normalize the basis before using it in the larger stacked matrix.
        basis = []
        for j in range(nullity):
            row = [ker[i,j] for i in range(len(cols))]
            divisor = gcd(*row)
            basis.append([x//divisor for x in row])
        return cols,basis

    @cache
    def all_tail_rows(v,w):
        result = []
        for k in range(1,F-v-w+1):   # includes output weight F
            d = v+w+k
            cols,basis = annihilator(d)
            for dual in basis:
                row = []
                for a in ambient(w):
                    row.append(sum(c*dual[cols[tuple(sorted(a+b))]]
                                   for b,c in series(v,d-sum(a))))
                divisor = gcd(*row) or 1
                result.append([c//divisor for c in row])
        return result

    def joint(vs,w,method):
        return [row for v in vs for row in method(v,w)]

    @cache
    def evaluate(src,tgt,w):
        # From source weight w to target w-1, starting with w=1.
        basis = ambient(w)
        n = len(ambient(w-1))
        assert basis[:n] == ambient(w-1) and basis[n:] == mons(w)
        weights = [w-sum(a) for a in basis]
        assert all(t>0 for t in weights[:n]) and not any(weights[n:])
        X,Y = joint(src,w,pair_rows),joint(tgt,w-1,pair_rows)
        E, H = rank(X),rank(Y)
        G = rank([row[n:] for row in X])
        pullback = [[a*b for a,b in zip(row,weights[:n],strict=True)]
                    + [0]*(len(basis)-n) for row in Y]
        # partial ker X lies in ker Y iff the pulled rows are in row(X).
        assert rank(X+pullback) == E
        # The unrestricted derivative is onto by integration. Its kernel
        # consists of T-independent forms, with rank G modulo ker X.
        Q = E-H-G
        assert Q >= 0
        if F <= 36:
            U,V = joint(src,w,all_tail_rows),joint(tgt,w-1,all_tail_rows)
            assert rank(U) == rank(X+U) == E
            assert rank(V) == rank(Y+V) == H
            assert rank([row[n:] for row in U]) == G
            lift, dim = fmpz_mat(U).nullspace()
            assert dim == len(basis)-E
            image = fmpz_mat(n,dim)
            for k in range(n):
                for l in range(dim):
                    image[k,l] = weights[k]*lift[k,l]
            assert not V or (fmpz_mat(V)*image).is_zero()
            assert n-H-image.rank() == Q
        return E,H,G,Q

    for i,j in cases:
        q = f-i*e-j*m
        r = i+j
        def exponents(c):
            return tuple(q+a*e+(c-a)*m for a in range(c+1))
        src,tgt = exponents(r-2),exponents(r-1)
        # Lists may contain exponents in the semigroup. Keep every test
        # but stop after the largest complementary weight of an actual gap.
        def gap(v):
            return all((v-a*e) % m for a in range(v//e+1))
        L = f-min(v for v in src if gap(v))
        assert f-min(v for v in tgt if gap(v)) < L
        X = joint(src,0,pair_rows)
        assert rank(X) == 1
        if F <= 36:
            assert rank(joint(src,0,all_tail_rows)) == 1
        E,H,G,Q = [1],[],[1],[]
        for w in range(1,L+1):
            b,h,g,d = evaluate(src,tgt,w)
            E.append(b)
            H.append(h)
            G.append(g)
            Q.append(d)
        assert G[1] == 0 and E[1] == 1
        assert E[-1] and not H[-1] and not Q[-1]
        verify_prediction(e,m,i,j,E,H,G,Q)
        print(e,m,i,j,q,'E',*E,'H',*H,'G',*G,'Q',*Q,flush=True)
        if r == 3:
            # The source E of (7) is the target for this earlier step.
            M,H0 = (e,m) if i == 1 else (m,e)
            B, Q1 = [1], []
            for w in range(1,f-q+1):
                b1, t1, g1, d1 = evaluate((q,),src,w)
                assert t1 == (E[w-1] if w <= len(E) else 0)
                B.append(b1)
                Q1.append(d1)
            first.append((M,H0,q,B,Q1))
        yield len(Q)


def verify_prediction(e,m,i,j,E,H,G,Q):
    # Formula comparison is performed after the Laurent ranks.
    ds = ([e] if i>=2 else []) + ([m] if j>=2 else [])
    three = len(ds)==2
    def mixed(t):
        z = lambda k: max(k+1,0)
        return (sum(z(t-d)-z(t-d-1)+z(t-d-2) for d in (0,e+m))
                - z(t-e-1) - z(t-m-1))
    def pure(d,t):
        u = lambda k: max(k//2+1,0)
        return u(t)-u(t-d-1)-u(t-d-2)+u(t-2*d-3)
    def shared(d,t):
        return int(t<=d) + int(2<=t<=d+1)
    def two(d,t):
        return (int(t==3)+2*int(4<=t<=6)
                +int(6<=t<d+2)+int(7<=t<d+3))
    assert len(E)-1 == max(e+m,2*max(ds))
    for w,b in enumerate(E):
        assert b == (mixed(w)+sum(pure(d,w)-shared(d,w) for d in ds)
                     - int(three and w==4))
        if w==0:
            assert G[0] == 1
            continue
        t = w-1
        assert H[t] == int(t<=e)+int(t<=m)-int(t<2)
        predicted = sum(two(d,t) for d in ds)
        if three:
            predicted += int(t in (7,8))-int(t in (3,4,6))
        assert Q[t] == predicted
        assert G[w] == b-H[t]-predicted
    top = max(t for t,c in enumerate(Q) if c)
    assert top == max(ds)+2 and Q[top] == (2 if ds == [4] else 1)
    assert sum(Q) == sum(2*d-1 for d in ds)-int(three)


def first_checks(first):
    # Exploratory. All observations are computed before testing the candidate.
    assert len(first) == 19
    assert sum(len(row[-1]) for row in first) == 442
    print("Exploratory first derivative: M H q dim_B dim_Q1 then Q1 from weight 0")
    for M,H,q,B,V in first:
        assert q == M*H-2*M-3*H > max(M,H)
        assert sum(B) == 2*comb(H+2,2)+(M-3)*comb(H+1,2)
        assert sum(V) == 2*H == sum(B)-2-(M-1)*comb(H+1,2)
        # x^6+x^8+x^10+x^12 + (x^7+x^9)[H-2]_x
        assert len(V) == M+2*H and len(V) > max(12,H+6)
        pred = [int(t in (6,8,10,12)) + int(7 <= t < H+5)
                + int(9 <= t < H+7) for t in range(len(V))]
        assert V == pred, (M,H,q,V,pred)
        print(M,H,q,sum(B),sum(V),*V)
    print("Exploratory first derivative cases and output weights",len(first),sum(len(t) for *_,t in first))


def main():
    first = []
    print('e m i j q E E_source H E_target G centered Q defect')
    pairs = cases = weights = small = small_weights = 0
    shapes = set()
    for e in range(4,51):
        for m in range(e+1,52):
            F = (e-1)*(m-1)
            if F>50 or gcd(e,m)!=1:
                continue
            inputs = [(i,j) for i in range(1,m) for j in range(1,e)
                      if i+j>=3 and F-1-i*e-j*m>m]
            if not inputs:
                continue
            pairs += 1
            for (i,j),n in zip(inputs,trial(e,m,inputs,first),strict=True):
                cases += 1
                weights += n
                shapes.add((e,m,min(i,2),min(j,2)))
                if F<=36:
                    small += 1
                    small_weights += n
    three = sum(i==j==2 for e,m,i,j in shapes)
    assert (pairs,cases,len(shapes),three) == (12,34,22,3)
    assert (weights+cases,weights,small,small_weights) == (633,599,5,71)
    print('Pairs, cases, shapes, three-branch shapes',pairs,cases,len(shapes),three)
    print('Source weights, output weights',weights+cases,weights)
    print('All-tail cases, output weights',small,small_weights)
    first_checks(first)


if __name__ == '__main__':
    main()
