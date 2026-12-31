"""51 quadratic omissions. Exact characteristic-zero certificate."""
import limit
import csv
from pathlib import Path
from collections import Counter
from math import prod
from functools import reduce
from itertools import permutations, product, combinations_with_replacement, combinations

import flint as f


def choices(path):
    """Canonical light sets under permutations outside u, with singleton 4 fixed."""
    names = list("12345") + ["".join(p) for p in combinations("12345", 2)]
    cases = Counter()
    with path.open(encoding="ascii", newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            if r["reason"] != "all_negative_open":
                continue
            assert r["new_bound"] == "2" and r["negative_signs"] == "3"
            w = dict(zip(names, map(int, r["profile"]), strict=True))
            observed = set(r["observed"].split(","))
            assert len(observed) == 6 and all(w[s] == 2 for s in observed)
            u, = set(s for s in names if w[s] == 2) - observed
            assert len(u) == 2
            a4, a5 = sorted(u, key=lambda i: -w[i])
            assert w[a4] and not w[a5] and all(w[i] == 0 for i in set("12345")-set(u))
            assert all(w[s] in (1, 2) for s in names[5:])
            assert sum(w.values()) == 18

            def light(t):
                items = [("Z", a4)]
                for h, i in enumerate(t):
                    # X_i, X_i + Z, X_i - Z correspond to jk, i4, i5.
                    items += [(str(h)+"0", t[h-1]+t[h-2]),
                              (str(h)+"+", i+a4), (str(h)+"-", i+a5)]
                return tuple(l for l,s in items if w["".join(sorted(s))] == 1)

            L = min(light(t) for t in permutations(set("12345") - set(u)))
            assert len(L) == 4
            cases[L] += 1
    assert len(cases) == 33 and sum(cases.values()) == 51
    return cases


ctx = f.fmpz_mpoly_ctx.get(("a","b"))
a,b = ctx.gens()
zero = 0*a
one = zero+1
k = [one,a,b]
d = [sum(k)-2*x for x in k]
W = [(sum(k)-k[i])*d[i-1]*d[i-2] for i in range(3)]


def Rp(X):
    """The two conic families on Z = 1. Main conic multiplied by product d_i."""
    if exceptional is not None:
        i = exceptional
        return X[i]*(X[i]-1)+2+a*(X[i-1]+1)*(X[i-2]+1)
    L = [x+1 for x in X]
    return 2*prod(d)-sum(W[i]*L[i-1]*L[i-2] for i in range(3))


def Qp(i,c,t):
    X = [zero]*3
    X[i] = c
    X[i-2] = t
    X[i-1] = -c-t
    return Rp(X)


def setup():
    """Restriction A*t^2 + B*t + C, used even for a double root."""
    Q = {}
    for i in range(3):
        for c in (-1,0,1):
            r = Qp(i,c,0)
            p = Qp(i,c,1)
            n = Qp(i,c,-1)
            R = [(p+n)//2-r,(p-n)//2,r]
            assert [R[0]*h*h+R[1]*h+R[2] for h in (-1,0,1)] == [n,r,p]
            # All three coefficients cannot vanish on any admissible conic.
            g = reduce(lambda x,y:x.gcd(y),R)
            Q[i,c] = [v//g for v in R]
    return Q


def exclusions():
    """Each factor here must be nonzero before any stripping."""
    F = [] if exceptional is not None else [*k,*d,*[sum(k)-v for v in k]]
    for i in range(3):
        for c in (-1,0,1):
            u,v,w = Q[i,c]
            F.append(u)  # Point Z = X_i = 0 would lie on four record lines.
            for t in (-1,0,1):
                if abs(t+c)<=1:
                    F.append(u*t*t+v*t+w)  # Three record lines would meet.
    g = one
    for p in F:
        assert p
        g = g*(p//g.gcd(p))
    return g


def strip(p):
    """Cancel only numerical content and factors known nonzero via G."""
    if not p:
        return p
    p = p.primitive()[1]
    while not (g:=p.gcd(G)).is_constant():
        p = p//g
    return p


def norm(v):
    g = reduce(lambda x,y:x.gcd(y),v,zero)
    if not g:
        return v
    den = g//strip(g)
    return [x//den for x in v]


def mul(u,v,r):
    """A times the product of u,v in the quotient by A*t^2+B*t+C."""
    A,B,C = r
    return (A*u[0]*v[0]-C*u[1]*v[1],
            A*(u[0]*v[1]+u[1]*v[0])-B*u[1]*v[1])


def val(terms,r):
    assert terms
    return reduce(lambda x,y:mul(x,y,r),terms)


def rowlist(L):
    z = int("Z" in L)
    B = [[c for c,s in zip([1,0,-1],["-","0","+"]) if str(i)+s in L]
         for i in range(3)]
    A = [[c for c in (-1,0,1) if c not in B[i]] for i in range(3)]
    U = []
    for i in range(3):
        h = len(B[i])+z-1
        assert h>=0
        # Basis X_i^s X_j^t Z^(h-s-t), t=0,1 as X_j^2 has nonzero coefficient.
        U.extend((i,m) for m in combinations_with_replacement((i,(i+1)%3,3),h)
                 if m.count((i+1)%3)<=1)
    rows = []
    light = []
    for i in range(3):
        j,k = (i+1)%3,(i+2)%3
        for c in A[i]+B[i]:
            r = Q[i,c]
            a0,b0,c0 = r
            X = [None,None,None,(one,zero)]
            X[i], X[j], X[k] = (one*c,zero),(zero,one),(-c*one,-one)

            def V(v,w):
                return X[v][0]-w,X[v][1]

            Y = []
            for l,m in U:
                if l==i:
                    Y.append((zero,zero))
                    continue
                # All numerator monomials have 5+z factors, hence the same scale.
                terms = [V(l,w) for w in (-1,0,1)]+[V(l,w) for w in A[l]]+[X[t] for t in m]
                assert len(terms)==5+z
                x,y = val(terms,r)
                Y.append((x,y) if l==j else (-x,-y))
            if c in A[i]:
                rows.extend([norm([q[0] for q in Y]),norm([q[1] for q in Y])])
            else:
                # Zero trace of (R_j-R_k)/(a_j a_k). The omitted a_i is constant.
                s,t = val([V(l,w) for l in (j,k) for w in A[l]],r)
                light.append(norm([(2*a0*s-b0*t)*u+(2*c0*t-b0*s)*v for u,v in Y]))
    return rows,light,U


def det(rows):
    """Fraction-free determinant up to sign, checking exact divisions."""
    M = [r[:] for r in rows]
    n = len(M)
    c = one
    for i in range(n-1):
        if not M[i][i]:
            j = next((j for j in range(i+1,n) if M[j][i]),None)
            if j is None:
                return zero
            M[j],M[i] = M[i],M[j]
        for j in range(i+1,n):
            for l in range(i+1,n):
                num = M[j][l]*M[i][i]-M[j][i]*M[i][l]
                M[j][l],rem = divmod(num,c)
                assert not rem
        c = M[i][i]
    return M[-1][-1]


def minors(L):
    # Try full pairs of remainder rows, then a further row.
    # Sorting by degree affects the cost only.
    obs,light,U = rowlist(L)
    rows = obs + light
    n = len(U)
    assert n == 5+4*int("Z" in L) and len(rows) == 14+int("Z" in L)
    degree = [max(p.total_degree() for p in row) for row in rows]
    index = []
    for pairs in combinations(range(len(obs)//2), (n-1)//2):
        i = [2*j+t for j in pairs for t in (0,1)]
        for h in range(len(rows)):
            if h not in i:
                index.append(i+[h])
    index.sort(key=lambda v: (sum(degree[j] for j in v),v))
    for I in index:
        M = [rows[j] for j in sorted(I,key=degree.__getitem__)]
        assert len(M)==len(set(I))==n
        p = det(M)
        if p:
            yield strip(p)


def check_rank(L,x,y):
    if not G(x,y):
        return True
    obs,light,U = rowlist(L)
    M = f.fmpz_mat([[p(x,y) for p in row] for row in obs+light])
    return M.rank() == len(U)


def roots(H,v):
    # Return a list only after complete division to a nonzero constant.
    if not H:
        return None
    assert H.degrees()[1 if v==a else 0] == 0
    ans = []
    for u in (1,-2,-4):
        if H(u,u)==0:
            ans.append(u)
            while H(u,u)==0:
                H = H//(v-u)
    return ans if H.is_constant() else None


def certify(L):
    H = K = zero
    old = []
    for m,p in enumerate(minors(L),1):
        if p.is_constant():
            return "constant",m
        if exceptional is not None:
            H = H.gcd(p)
            if H.is_constant():
                return "gcd",m
            xx = roots(H,a)
            if xx and all(check_rank(L,x,0) for x in xx):
                return "rank",m
            continue
        for q in old:
            if not q.gcd(p).is_constant():
                continue
            # If neither polynomial involves one variable the univariate gcd
            # already excludes a common zero.
            if any(p.degrees()[h]==q.degrees()[h]==0 for h in (0,1)):
                return "univariate",m
            H = strip(H.gcd(p.resultant(q,1)))
            K = strip(K.gcd(p.resultant(q,0)))
            if (H and H.is_constant()) or (K and K.is_constant()):
                return "resultant",m
            xx = roots(H,a)
            yy = roots(K,b)
            if xx and yy and all(check_rank(L,x,y) for x,y in product(xx,yy)):
                return "rank",m
        old.append(p)
    raise ArithmeticError("No certificate for %s" % (L,))


def main(path):
    global exceptional,Q,G
    cases = choices(path)
    print("Light sets up to relabelling:",len(cases),"choices:",sum(cases.values()))
    print("Singleton 4 light or observed (representatives, choices):",
          [(sum(("Z" in L)==z for L in cases),sum(cases[L] for L in cases if ("Z" in L)==z))
           for z in (True,False)])
    for exceptional in (None,0,1,2):
        Q = setup()
        G = exclusions()
        verdict = [certify(L) for L in sorted(cases)]
        assert len(verdict)==33
        print("Main" if exceptional is None else "Exceptional "+str(exceptional+1),
              sorted(Counter(u for u,v in verdict).items()),"max minors",max(v for u,v in verdict))
    print("All 33 representatives, 51 choices: two completions excluded.")


if __name__ == "__main__":
    main(Path(__file__).resolve().parents[1]/"results"/"choices166.tsv")
