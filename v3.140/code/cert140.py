"""Verify the quartic identity over Q. No optimization software is used."""
from pathlib import Path
import json
from flint import fmpz_mat, fmpq_mpoly_ctx
from math import prod
from itertools import combinations_with_replacement as cwr
ROOT = Path(__file__).resolve().parents[1]

from functools import reduce
import limit
from collections import Counter
from itertools import product
from math import gcd

quadratic = "FHIJLNO"
blocks = dict(zip("ABFGHIJKLMNO", "1 2 12 13 14 15 23 24 25 34 35 45".split()))
rows = []
for v in product(range(-2, 3), repeat=5):
    if sum(v) or gcd(*v) != 1 or v < tuple(-x for x in v):
        continue
    b = {a: sum(v[int(p) - 1] for p in m) for a, m in blocks.items()}
    e = 9 - sum(1 + (a in quadratic) for a in b if not b[a])
    rows.append((v, b, e))
assert len(rows) == 165


def add(*args):
    z = Counter()
    for x in args:
        z.update(x)
    return {k: v for k, v in z.items() if v}


def scl(m, u):
    return {k: v * m for k, v in u.items() if v * m}


def sub(a, b):
    return add(a, scl(-1, b))


def uniq(forms):
    return [
        dict(a)
        for a in dict.fromkeys(
            tuple(sorted(row.items(), key=lambda p: str(p[0]))) for row in forms
        )
    ]


def sgn(x):
    return (x > 0) - (x < 0)


def mul(*fs):
    def m(f, g):
        ans = Counter()
        for a, b in f.items():
            for c, d in g.items():
                ans[tuple(sorted(a + c))] += b * d
        return {k: v for k, v in ans.items() if v}

    return reduce(m, fs)


def unit(i):
    return {(i,): 1}


def sq(a):
    return mul(a, a)


def normalize(F):
    g = reduce(gcd, F.values(), 0)
    if not g:
        return F
    return {a: b // g for a, b in F.items()}


def tests(k=1):
    """Eight lists A1,B1,...,A4,B4. Mark order kbMa after the cut at G."""
    assert k == 1
    x = [{}, unit(1), unit(2), unit(3)]
    A = [None, [sub(x[j], x[j-1]) for j in range(1,4)],
         [sub(scl(4,unit(30+j)),sq(unit(4+j))) for j in range(7)], [], []]
    B = [None, [], [], [], []]
    for row,(v,b,e) in enumerate(rows):
        h = b['G']
        r = e + int(not h)
        if r > 4:
            continue
        iv = [j for j,c in enumerate('KBMA') if not b[c]]
        fac = [(x[j],{}) for j in iv]
        fac += [(unit(4+i),unit(30+i)) for i,c in enumerate(quadratic) if not b[c]]
        assert 9-r == 2*len(fac)-len(iv)
        a = [{():h} if h else {}]
        for t in (11,40,50,60):
            a.append(add(*(scl(d,unit(t+j)) for j,d in enumerate(v[:4]))))
        for s,p in fac:
            for j in range(1,5):
                a[j] = sub(a[j],mul(s,a[j-1]))
                if j>=2:
                    a[j] = sub(a[j],mul(p,a[j-2]))
        for j in range(r+1,5):
            factor = 1 if j==4 else (sgn(h) if h else -1)
            if a[j]:
                B[j].append(scl(factor,a[j]))
        def value(q):
            out = {}
            for j in range(r+1):
                out = add(mul(out,q),scl((-1)**j,a[j]))
            return out
        def sign(j):
            return sgn(b['KBMA'[j]])*(-1)**((j!=2)+1+sum(i>j for i in iv))
        if r>=2:
            for j in range(4):
                if j not in iv:
                    A[r].append(scl(sign(j),value(x[j])))
        elif r==1:
            uses = {0:[0],11:[1],13:[1],59:[1,2],65:[2,3],84:[0,3]}
            for j in uses[row]:
                assert j not in iv
                A[1].append(scl(sign(j),value(x[j])))
        if row==55:
            assert r==3 and h==0 and [sign(j) for j in range(4)]==[-1,-1,1,1]
            for i,j in [(0,2),(1,3)]:
                sec = sub(a[2],mul(a[1],add(x[i],x[j])))
                assert mul(sec,sub(x[j],x[i])) == sub(value(x[j]),value(x[i]))
                A[2].append(sec)
        if row==61:
            assert h==1 and e==2 and [sign(j) for j in (1,2,3)]==[-1,-1,1]
            disc = sub(sq(a[1]),scl(4,a[2]))
            A[1].append(sub(add(x[1],x[3]),a[1]))
            A[2].extend([disc,sub(disc,sq(sub(x[2],x[1])))])
    return [uniq(map(normalize,g)) if j<4 else g for j in range(1,5) for g in (A[j],B[j])]


def reduce_tests():
    raw = tests()
    assert list(map(len,raw)) == [13,4,28,10,40,17,45,29]
    pivots = [(range(11,15),range(4)),([*range(40,44),*range(30,36)],range(10)),
              (range(50,54),[0,1,3,7]),(range(60,64),[0,1,3,9])]
    R = fmpq_mpoly_ctx.get(tuple('bmaFHIJLNOo'))
    x = R.gens()
    var = dict(zip([*range(1,11),36],x,strict=True))
    z,one = R.constant(0),R.constant(1)
    def image(g):
        return sum((c*prod((var[t] for t in m),start=one) for m,c in g.items()),z)
    dets = []
    for j,(w,ix) in enumerate(pivots):
        eq = [raw[2*j+1][i] for i in ix]
        mat = fmpz_mat([[q.get((t,),0) for t in w] for q in eq])
        dets.append(int(mat.det()))
        inv = mat.inv()
        for t in w:
            var[t] = z
        b = list(map(image,eq))
        for l,t in enumerate(w):
            var[t] = -sum((inv[l,i]*p for i,p in enumerate(b)),z)
        assert not any(map(image,eq))
    B = [[p for p in map(image,g) if p] for g in raw]
    assert list(map(len,B)) == [13,0,28,0,40,13,45,25]
    for j,g in enumerate(B):
        assert all(sum(m)+m[-1]==1+j//2 for p in g for m in p.to_dict())
    assert dets==[1,-2,1,1]
    # All tests on the positive a-axis are determined by homogeneity.
    axis = (0,0,1,0,0,0,0,0,0,0,0)
    for j,group in enumerate(B):
        for p in group:
            value = p(*axis)
            assert (value==0 if j%2 else value>=0)
    assert B[0][2] == x[2]-x[1]
    print("Nonnegative a-axis satisfies the full weak system.")
    print("Pivot determinants",*dets)
    print("Before",*map(len,raw),"after",*map(len,B))
    return R,B


def verify(path=ROOT/'data'/'quartic140.json'):
    R,B = reduce_tests()
    x = list(R.gens()[:10])
    y = [prod(p) for p in cwr(x,2) if p!=(x[2],x[2])] + [R.gens()[10]]
    A,_,C,_,D,E,F,L = B
    P = [*map(prod,cwr(A,4)),*(a*b*c for a,b in cwr(A,2) for c in C),
         *map(prod,cwr(C,2)),*(a*b for a in A for b in D),*F]
    Q = [a*b for a in x for b in E]+L
    data = json.loads(path.read_text('ascii'))
    assert set(data)=={'w','c','G','H'}
    w,c,G,H = (data[k] for k in ('w','c','G','H'))
    assert len(w)==len(P)==5339 and len(c)==len(Q)==155
    assert len(y)==55 and len(H)==7
    assert all(type(a) is int for a in w+c) and min(w)>=0
    print("Nonnegative terms",len(w),"positive weights",sum(a>0 for a in w))
    print("Equality terms",len(c))
    def gram(M,u):
        n = len(u)
        assert len(M)==n and all(len(row)==n for row in M)
        assert all(type(M[i][j]) is int and M[i][j]==M[j][i] for i in range(n) for j in range(n))
        for k in range(1,n+1):
            det = fmpz_mat([row[:k] for row in M[:k]]).det()
            assert det>0
        print("Positive leading minors",n,"last determinant digits",len(str(det)))
        for k in range(1,n+1):
            shifted = [[M[i][j] - (10**8 if i==j else 0) for j in range(k)] for i in range(k)]
            assert fmpz_mat(shifted).det()>0
        return sum((M[i][j]*u[i]*u[j] for i in range(n) for j in range(n)),R.constant(0))
    total = gram(G,y)
    for i in range(7):
        total += C[i]*gram(H[i],x)
    for alpha,p in zip(w+c,P+Q,strict=True):
        total += alpha*p
    exponents = {tuple(map(int,m)) for m in total.to_dict()}
    assert not exponents and not total
    assert y[0]==x[0]**2 and all(u**2 in y for u in x if u!=x[2])
    print("All 125 leading minors also positive after subtracting 10^8 I.")
    print("All 715 + 55 + 1 weighted quartic coefficients vanish over Q.")
    print("The remaining real order AGkbM is excluded.")


if __name__ == '__main__':
    verify()
