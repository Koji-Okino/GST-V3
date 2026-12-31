"""Verify by ordinary monic division in X, using only the chart with G at infinity."""
import json
from itertools import product, combinations_with_replacement as cwr
from math import prod, gcd
from pathlib import Path
import limit
from flint import fmpz_mat, fmpz_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
IDS = (*range(1, 15), *range(30, 37), *range(40, 44), *range(50, 54), *range(60, 64))
R = fmpz_mpoly_ctx.get(('X',) + tuple('t'+str(t) for t in IDS), 'lex')
X = R.gen(0)
V = dict(zip(IDS, R.gens()[1:], strict=True))
ZERO = R.constant(0)


def generate():
    # G at infinity, finite signed order kbMa. The signs below include
    # division by the negative leading block difference.
    marks = (ZERO, V[1], V[2], V[3])
    pairs = [(V[4+i], V[30+i]) for i in range(7)]
    linear = [X-t for t in marks]
    quadratic = [X**2-s*X+p for s,p in pairs]
    groups = [[marks[j+1]-marks[j] for j in range(3)], [],
              [4*p-s*s for s,p in pairs], [], [], [], [], []]
    def record(index, poly):
        assert poly
        if index < 6:
            poly = poly // poly.content()
            if poly in groups[index]:
                return
        groups[index].append(poly)

    # Enumerate four coordinates independently, then force sum zero.
    seen = []
    for head in product(range(-2,3), repeat=4):
        tail = -sum(head)
        row = head + (tail,)
        if abs(tail) > 2 or gcd(*head) != 1 or next(c for c in head if c) < 0:
            continue
        index = len(seen)
        i,j,k,l,t = row
        h = i+k
        weights = (j+l, j, k+l, i)
        # The four finite blocks are K,B,M,A and the pairs are F,H,I,J,L,N,O.
        sums = (i+j, i+l, i+t, j+k, j+t, k+t, l+t)
        D = prod((P for P,c in zip(linear+quadratic, weights+sums, strict=True)
                  if not c), start=R.constant(1))
        n = 9-int(D.degrees()[0])
        seen.append(n)
        assert 0 <= n <= 9
        if n > 4:
            continue
        # Only [X^9] through [X^5] affect the quotient upon multiplication
        # by X^(4-n). Its five coefficients include the forced zero entries.
        top = h*X**9
        for step, start in enumerate((11,40,50,60),1):
            top += (-1)**step * X**(9-step) * sum(c*V[start+r]
                                                 for r,c in enumerate(head))
        numerator = X**(4-n)*top
        quotient, remainder = divmod(numerator, D)
        assert numerator == quotient*D + remainder
        assert not remainder or remainder.degrees()[0] < D.degrees()[0]
        buckets = [{} for _ in range(5)]
        for powers, value in quotient.to_dict().items():
            assert 0 <= powers[0] <= 4
            buckets[4-powers[0]][(0,)+powers[1:]] = value
        q = [R.from_dict(bucket) for bucket in buckets]
        assert q[0] == h
        # Sign orientation of the equation list, including a missing
        # ninth-degree term if the G block sum is zero.
        for degree in range(n+1,5):
            scale = 1
            if degree < 4:
                scale = (-1)**degree * (1 if h > 0 else -1)
            if q[degree]:
                record(2*degree-1, scale*q[degree])
        # Evaluate the quotient through its constant term. Quadratic
        # factors are positive. For the sign of the linear factors use
        # the four test locations 0,1,2,3 in the same order as the marks.
        for u, (point, mass, orientation) in enumerate(
                zip(marks, weights, (1,1,-1,1), strict=True)):
            if not mass:
                continue
            visible = mass * orientation * prod(u-v for v,c in enumerate(weights) if not c)
            check = sum(q[r] * point**(n-r) for r in range(n+1))
            check = check if visible > 0 else -check
            if n == 0:
                assert check.is_one()
            elif n == 1 and not h:
                assert index == 0
                if u == 0:
                    record(0,check)
            elif n == 1:
                # Exactly the finite endpoints bounding the linear root.
                if u in {11:(1,),13:(1,),59:(1,2),65:(2,3),84:(0,3)}[index]:
                    record(0, check)
            else:
                record(2*n-2, check)
        if index == 55:
            # The residual is at most quadratic. Compare values at
            # M and K, then at A and B, by their divided differences.
            assert n == 3 and h == 0 and weights == (-1,-1,-1,1)
            record(2, q[1]*marks[2] + q[2])
            record(2, q[1]*(marks[3]+marks[1]) + q[2])
        if index == 61:
            # Roots r < b < m < s < a. The upper-end product bound
            # equals evaluation at a and has already been included.
            assert n == 2 and h == 1 and weights == (0,-1,1,1)
            spread = q[1]**2 - 4*q[2]
            record(2, spread)
            record(2, spread-(marks[2]-marks[1])**2)
            record(0, marks[1]+marks[3]+q[1])
    assert len(seen) == 165
    assert [seen.count(j) for j in range(5)] == [4,6,7,12,15]
    return groups


def encoded(poly):
    out = {}
    for exps, coefficient in poly.to_dict().items():
        assert exps[0] == 0
        key = tuple(t for t,m in zip(IDS, exps[1:], strict=True) for _ in range(m))
        out[key] = int(coefficient)
    return out


def substitute(groups):
    # Scale the ten ordinary coordinates by two and the last by four.
    # Cramer's rule then gives integer polynomials, including weight two.
    steps = [
        (list(range(11,15)), [0,1,2,3]),
        ([40,41,42,43,30,31,32,33,34,35], list(range(10))),
        ([50,51,52,53], [0,1,3,7]),
        ([60,61,62,63], [0,1,3,9]),
    ]
    S = fmpz_mpoly_ctx.get(tuple('bmaFHIJLNOo'))
    x = S.gens()
    scale = [2*y for y in x[:10]] + [4*x[10]]
    value = dict(zip([*range(1,11),36],scale,strict=True))
    zero = S.constant(0)
    def image(poly):
        return poly.compose(zero, *(value.get(i,zero) for i in IDS))
    dets = []
    for weight,(cols,indices) in enumerate(steps,1):
        selected = [groups[2*weight-1][i] for i in indices]
        matrix = []
        for f in selected:
            derivs = [f.derivative(IDS.index(t)+1) for t in cols]
            assert all(v.is_constant() for v in derivs)
            matrix.append([int(v.leading_coefficient()) if v else 0 for v in derivs])
        det = int(fmpz_mat(matrix).det())
        assert det
        dets.append(det)
        rhs = [-image(f) for f in selected]
        # Expand the determinant along the replaced column.
        for j,t in enumerate(cols):
            num = zero
            for i,b in enumerate(rhs):
                small = [r[:j]+r[j+1:] for r in matrix[:i]+matrix[i+1:]]
                cofactor = (-1)**(i+j)*int(fmpz_mat(small).det())
                num = num + cofactor*b
            value[t] = num // det
            assert value[t]*det == num
        assert all(not image(f) for f in selected)
    assert dets == [1,-2,1,1]
    assert set(value) == set(IDS)
    final = []
    for i,group in enumerate(groups):
        out = []
        for f in group:
            poly = image(f)
            if not poly:
                assert i % 2 == 1
                continue
            assert all(sum(m)+m[-1] == i//2+1 for m in poly.monoms())
            out.append(poly)
        final.append(out)
    assert [len(g) for g in final] == [13,0,28,0,40,13,45,25]
    print("Cramer's rule over the integers verified all 22 pivot equations.")
    return final


def positive(rows, size):
    assert len(rows) == size and all(len(r) == size for r in rows)
    assert all(type(t) is int for row in rows for t in row)
    M = fmpz_mat(rows)
    assert M == M.transpose()
    # A real symmetric matrix has only real eigenvalues. Strictly positive
    # coefficients of det(tI+M) rule out every nonpositive eigenvalue.
    char = (-M).charpoly().coeffs()
    assert len(char) == size+1 and all(c > 0 for c in char)
    return M


def nodes():
    # Set b=1. The remaining nine ordinary variables and one variable of
    # weight two have a downward-closed exponent set of weight at most four.
    # Evaluate at those same multi-indices. In the falling-factorial basis
    # this is triangular with nonzero diagonal. Homogeneity recovers b.
    for last in range(3):
        for counts in cwr(range(10), 4-2*last):
            yield (1, *(counts.count(j) for j in range(1,10)), last)


def verify(groups, path):
    data = json.loads(path.read_text('ascii'))
    assert set(data) == {'w','c','G','H'}
    w, c = data['w'], data['c']
    assert all(type(t) is int for t in w+c) and all(t >= 0 for t in w)
    assert (len(w),len(c),len(data['H'])) == (5339,155,7)
    gram = positive(data['G'],55)
    blocks = [positive(h,10) for h in data['H']]
    print("Eight symmetric Gram matrices verified by their characteristic polynomials.")
    def quad(M,x):
        col = fmpz_mat(len(x),1,x)
        return int((col.transpose() * (M*col))[0,0])
    def dot(xs,ys):
        return sum(u*v for u,v in zip(xs,ys,strict=True))
    pts = list(nodes())
    assert len(set(pts)) == len(pts) == 771
    for point in pts:
        A,_,C,_,D,E,F,L = [[int(p(*point)) for p in g] for g in groups]
        x = [2*u for u in point[:10]]
        y = [x[i]*x[j] for i in range(10) for j in range(i,10) if i != 2 or j != 2]
        y.append(4*point[-1])
        assert y[0] == 4
        total = quad(gram,y)
        total += dot(C[:7], [quad(M,x) for M in blocks])
        total += dot(c, [u*v for u in x for v in E]+L)
        def strict():
            for u,v,s,t in cwr(A,4):
                yield u*v*s*t
            for u,v in cwr(A,2):
                for t in C:
                    yield u*v*t
            for u,v in cwr(C,2):
                yield u*v
            for u in A:
                for v in D:
                    yield u*v
            yield from F
        total += dot(w,strict())
        assert total == 0, point
    print("Integer identity verified at all 771 determining nodes.")


if __name__ == '__main__':
    raw = generate()
    assert list(map(len,raw)) == [13,4,28,10,40,17,45,29]
    from cert140 import tests
    assert [list(map(encoded,g)) for g in raw] == tests()
    print("Ordinary monic division reproduces all 186 input polynomials in order.")
    verify(substitute(raw),ROOT/'data'/'quartic140.json')
