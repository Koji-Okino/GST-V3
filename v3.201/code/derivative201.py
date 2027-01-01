"""Direct rational calculation of the differentiation cokernel in Taylor bases.

The quotient calculation uses commutators and the defining tails. Gaussian
polynomials are used only for the final comparison with the alternating sum.
"""
from collections import Counter
from functools import cache
from math import comb, gcd
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq, fmpq_mat, fmpz_poly


@cache
def words(w, u, h, low=1):
    """Monomials of weight w in d_1,...,d_u, of ordinary degree at most h."""
    if w == 0:
        return ((),)
    if h == 0:
        return ()
    return tuple((i,)+m for i in range(low, min(w,u)+1)
                 for m in words(w-i, u, h-1, i))


def times(m, i):
    return tuple(sorted(m+(i,))) if i else m


def matrix(rows, basis):
    ix = {a: i for i, a in enumerate(basis)}
    mat = fmpq_mat(len(rows), len(ix))
    for j, row in enumerate(rows):
        for a, val in row.items():
            if val:
                mat[j, ix[a]] = val
    return mat


class Quotient:
    """B_u, with d_0=1. Test a basis candidate rather than assuming it.

    For ordinary degree <= H use the words themselves. For degree H+1
    solve for reductions by increasing weight. At weight w impose all
    commutators on words of degree H and the new tail equation, if any.
    Commutators on shorter words agree by construction. Full pivoting in
    the reduction columns proves spanning by induction. Consistency gives
    commuting operators on the candidate basis killing all defining tails
    on the cyclic vector 1, which proves independence: the operators
    generate the candidate space from 1 and give a representation of
    the defining quotient. All higher words reduce by multiplication.
    """

    def __init__(self, M, H, u):
        self.H, self.u, self.rules = H, u, {}
        tails = [{(): fmpq(1)}]
        for w in range(1, (H+1)*u+1):
            normal = self.basis(w)
            edge = [a for a in words(w,u,H+1) if len(a)==H+1]
            rows = []
            if w <= H+u:
                # U (U^(H/M))' = (H/M) U' U^(H/M). After H all
                # preceding tails have already been imposed as zero.
                b = Counter()
                for i in range(max(1,w-H), min(w,u)+1):
                    c = fmpq((H+M)*i-M*w, M*w)
                    for a, v in tails[w-i].items():
                        b[times(a,i)] += c*v
                if w <= H:
                    tails.append(b)
                else:
                    rows.append(b)
            for i in range(1,u+1):
                for j in range(i+1,u+1):
                    for a in self.basis(w-i-j):
                        if len(a) != H:
                            continue
                        row = Counter()
                        for b, c in self.rules[times(a,i)].items():
                            row[times(b,j)] += c
                        for b, c in self.rules[times(a,j)].items():
                            row[times(b,i)] -= c
                        rows.append(row)
            if not rows and not edge:
                continue
            mat, rank = matrix(rows, tuple(edge)+normal).rref()
            assert rank == len(edge), (M,H,u,w,rank,len(edge))
            for k, a in enumerate(edge):
                assert mat[k,k] == 1
                self.rules[a] = {b: -mat[k,rank+l] for l,b in enumerate(normal)
                                 if mat[k,rank+l]}

    def basis(self, w):
        return words(w,self.u,self.H) if 0 <= w <= self.u*self.H else ()

    def reduce(self, a):
        if self.u+1 in a:  # projection B_p to B_(p-1)
            return {}
        return {a: 1} if len(a) <= self.H else self.rules[a]

    def mul(self, w, i):
        return matrix([self.reduce(times(a,i)) for a in self.basis(w-i)],
                      self.basis(w))


def derivative(M, target, a):
    """d_i' = (M+1-i)d_(i-1), followed by projection."""
    out = Counter()
    for k, i in enumerate(a):
        b = times(a[:k]+a[k+1:], i-1)
        for m, c in target.reduce(b).items():
            out[m] += (M+1-i)*c
    return out


def descent(M, source, target):
    # Projection and its derivative must respect every reduction rule.
    # This suffices for all words by the product rule.
    for a, row in source.rules.items():
        s, t = Counter(target.reduce(a)), derivative(M,target,a)
        for b, c in row.items():
            for m, v in target.reduce(b).items():
                s[m] -= c*v
            for m, v in derivative(M,target,b).items():
                t[m] -= c*v
        assert not any(s.values()) and not any(t.values())


def direct(M, H, p):
    S, T = Quotient(M,H,p), Quotient(M,H,p-1)
    descent(M,S,T)
    centered = [fmpq_mat([[1]])]
    dims = []
    for w in range(1,p*H+1):
        src, tgt = S.basis(w), T.basis(w-1)
        D = matrix([derivative(M,T,a) for a in src], tgt)
        # Multiply the centered image at weight w-i by M^i z_i, using
        # Z(X)=Z(T+(X-d_1/M)). Evaluate the translation by Horner's rule.
        rows = []
        for i in range(2,min(w,M)+1):
            R = centered[w-i]
            if not R.nrows():
                continue
            B = ((-1)**i*comb(M,i))*R
            for j in range(1,i+1):
                k = w-i+j
                B = B*S.mul(k,1)
                if j <= p:
                    c = (-1)**(i-j)*comb(M-j,i-j)*M**j
                    B += c*(R*S.mul(k,j))
            rows.extend(B.tolist())
        C = fmpq_mat(rows) if rows else fmpq_mat(0,len(src))
        assert (C*D).rank() == 0
        E, rc = C.rref()
        centered.append(fmpq_mat(E.tolist()[:rc]) if rc else fmpq_mat(0,len(src)))
        rd = D.rank()
        assert rd == len(tgt)
        dims.append(len(src)-rd-rc)
    return dims


x = fmpz_poly([0,1])


@cache
def gaussian(a, b):
    if b < 0 or b > a:
        return fmpz_poly([])
    if not b or a == b:
        return fmpz_poly([1])
    return gaussian(a-1,b)+x**(a-b)*gaussian(a-1,b-1)


def check(M, H, n):
    d, p, q = n+1, M-n-1, n*H-M
    assert gcd(M,H)==1 and q>max(M,H) and p>0
    dims = direct(M,H,p)
    rhs = fmpz_poly([])
    for j in range(2,M//d+1):
        L = M-j*d
        T = gaussian(H+L,L)-x**(H-j)*gaussian(H+L-1,L-1)
        e = (j-1)*q+comb(j+1,2)-1
        rhs += (-1)**j*x**e*gaussian(H,j)*T
    assert fmpz_poly(dims[::-1])*gaussian(H,1) == rhs, (M,H,n,dims)
    print("M H n p q",M,H,n,p,q,"weights",len(dims),"total",sum(dims),
          "Q",",".join(map(str,dims)),flush=True)
    return len(dims)


if __name__ == "__main__":
    cases = [(6,7,2), (7,8,2), (7,8,3), (8,7,3), (8,9,3), (9,7,3),
             (10,7,4), (11,6,4), (12,5,5)]
    print("cases",len(cases),"weights",sum(check(*a) for a in cases))
