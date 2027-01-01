"""Nine supplementary rank checks for (43) and the lifting step of (48).

Use coefficients of translated polynomials in the rectangle at v = 1.
All ranks are exact over F_65521. The rectangle dimensions are checked
weight by weight. Thus the modular image ranks are lower bounds over Q
and are compared with the characteristic-zero ceilings of Section 7.
These tests sample nine triples. The general proof is in the paper.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from math import comb, factorial, gcd
from flint import nmod_mat

P = 65521


def exponents(w, r):
    """Weighted monomials in the coefficients of a monic polynomial."""
    if not r:
        if not w:
            yield ()
        return
    for j in range(w // r + 1):
        for mon in exponents(w - j*r, r - 1):
            yield mon + (j,)


def rectangle(h, r):
    # Count partitions fitting in an h by r rectangle.
    c = [1] + [0] * (h*r)
    for j in range(1, r+1):
        for i in range(j, h*r+1):
            c[i] += c[i-j]
        for i in range(h*r, h+j-1, -1):
            c[i] -= c[i-h-j]
    return c


def coeff(alpha, mon):
    """Multinomial coefficient of the indicated monomial in U^alpha."""
    z = 1
    for i in range(sum(mon)):
        z = z * (alpha-i) % P
    for m in mon:
        z = z * pow(factorial(m), -1, P) % P
    return z


def multiplication(n, p, alpha):
    """Matrices for multiplication by coefficients of U in A_{n,p}."""
    top = n*p
    mons = [list(exponents(w, p)) for w in range(top+1)]
    basis, reduce = [], {}
    d = comb(n+p, p)
    for w, terms in enumerate(mons):
        idx = {t:i for i,t in enumerate(terms)}
        rows = []
        for j in range(n+1, min(w, n+p)+1):
            relation = [(t, coeff(alpha,t)) for t in mons[j]]
            for b in mons[w-j]:
                row = [0]*len(terms)
                for t,z in relation:
                    row[idx[tuple(i+l for i,l in zip(t,b))]] = z
                rows.append(row)
        pivots = {}
        if rows:
            rr, rank = nmod_mat(rows, P).rref()
            for row in rr.tolist()[:rank]:
                pivots[next(i for i,z in enumerate(row) if z)] = row
        free = [i for i in range(len(terms)) if i not in pivots]
        assert len(free) == rectangle(n,p)[w]
        first = len(basis)
        basis.extend(terms[i] for i in free)
        for i,t in enumerate(terms):
            if i in pivots:
                reduce[t] = [(first+k, (-int(pivots[i][j])) % P)
                             for k,j in enumerate(free) if pivots[i][j]]
            else:
                reduce[t] = [(first+free.index(i),1)]
    assert len(basis) == d
    mats = []
    for j in range(p):
        mat = nmod_mat(d,d,P)
        for i,b in enumerate(basis):
            t = list(b)
            t[j] += 1
            for k,z in reduce.get(tuple(t), ()):  # Above the top degree is zero.
                mat[i,k] = z
        mats.append(mat)
    return mats


def centered(raw, degree):
    # Center S(z) by replacing it with (1-bz)^degree S(z/(1-bz)).
    # Here b = [z]S / degree. Input entries are multiplication matrices.
    shift = raw[1] * (-pow(degree, -1, P) % P)
    out = {}
    for j in range(2,degree+1):
        acc = raw[0] * comb(degree,j)
        for i in range(1,j+1):
            acc = acc * shift + raw[i] * comb(degree-i,j-i)
        out[j] = acc
    return out


def ranks(gens, top):
    """Span all products of a given homogeneous weight before evaluation."""
    d = gens[2].ncols()
    rows = [nmod_mat(1,d,[1]+[0]*(d-1),P)]
    for k in range(1,top+1):
        candidates = []
        for w,mat in gens.items():
            if w<=k and rows[k-w] is not None:
                candidates.extend((rows[k-w]*mat).tolist())
        if candidates:
            rr,rank = nmod_mat(candidates,P).rref()
            rows.append(nmod_mat(rr.tolist()[:rank],P) if rank else None)
        else:
            rows.append(None)
    return [a.nrows() if a is not None else 0 for a in rows]


def check(p,H):
    M = p*(H+1)+2
    while gcd(M,H)!=1 or (M-p-1)*H-2*M <= max(M,H):
        M += 1
    a = H*pow(M,-1,P) % P
    n = H-1
    mats = multiplication(n,p,a)
    unit = mats[0]**0
    # Compute the coefficients of U^a by the ordinary binomial expansion.
    F = []
    for j in range(n+1):
        total = unit*0
        for term in exponents(j,p):
            z = unit*coeff(a,term)
            for e,mat in zip(term,mats):
                if e:
                    z = z * (mat**e)
            total += z
        F.append(total)
    D = ranks(centered(F,n),p*n)
    ref = rectangle(n,p)
    for k,h in enumerate(rectangle(n,p-1),1):
        ref[k] -= h
    assert D == ref and sum(D) == comb(H+p-2,p)
    R = [unit] + [F[i]-F[i-1] for i in range(1,H)] + [-F[n]]
    K = 2*((3*p*n)//2)
    rk = ranks(centered(R,H),K+3)
    assert rk[K] == rk[K+3] == sum(D)
    print(p,H,M,unit.nrows(),sum(D),K,rk[K],K+3,rk[K+3],*D)


if __name__ == '__main__':
    assert all(P % i for i in range(2,257))
    print("F_65521, coefficient translation, v=1")
    print("p H M dimA dimD K rank(K) K+3 rank(K+3) D coefficients from zero")
    for p in (2,3,4):
        for H in (4,5,6):
            check(p,H)
