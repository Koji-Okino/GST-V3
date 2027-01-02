"""Finite checks using multiplication matrices instead of symbolic dual columns."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from math import comb, factorial, gcd
from flint import nmod_mat

P = 65521
assert all(P%i for i in range(2,257))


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


def check(p,H,M):
    assert M>2*p and gcd(M,H)==1 and (M-p-1)*H-2*M>max(M,H)
    a=H*pow(M,-1,P)%P
    n=H-1
    mats=multiplication(n,p,a)
    unit=mats[0]**0
    F=[]
    for j in range(n+1):
        total=unit*0
        for term in exponents(j,p):
            z=unit*coeff(a,term)
            for e,mat in zip(term,mats):
                if e:
                    z=z*(mat**e)
            total+=z
        F.append(total)
    R=[unit]+[F[i]-F[i-1] for i in range(1,H)]+[-F[n]]
    C=centered(R,H)
    assert C[2].rank()==unit.nrows()
    from itertools import combinations_with_replacement
    from functools import cache
    @cache
    def apply(parts):
        if not parts:
            return nmod_mat(1,unit.nrows(),[1]+[0]*(unit.nrows()-1),P)
        return apply(parts[:-1])*C[parts[-1]]
    for k in [p*max(6,H)+2,p*max(6,H)+3]:
        rows=[]
        for z in combinations_with_replacement([0,3]+list(range(4,H+1)),p):
            parts=tuple(b for i in z for b in ((3,3) if i==3 else (i,) if i else ()))
            slack=k-sum(parts)
            parts+=(3,)*(slack%2)
            slack=k-sum(parts)
            assert slack>=0 and slack%2==0
            parts+=(2,)*(slack//2)
            rows.append(apply(parts).tolist()[0])
        assert len(rows)==comb(H+p-2,p)
        rank=nmod_mat(rows,P).rank()
        assert rank==len(rows)
        print(p,H,M,k,len(rows),rank,flush=True)
    apply.cache_clear()
if __name__=='__main__':
 for H in range(4,11):
    for p in range(2,10):
        if comb(H+p-1,p)>225: break
        M=2*p+1
        while gcd(M,H)!=1 or (M-p-1)*H-2*M<=max(M,H):
            M+=1
        check(p,H,M)
