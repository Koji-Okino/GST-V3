"""Check the original 18-column linear obstruction without interpolation."""
import limit
from lift151 import F, pt, roots, X, Y, check

def rowgen(r):
    """First the norm, then trace, then derivative at equal heights."""
    for i, (q, m, h, k, pairs) in enumerate(r['marks']):
        x, y = pt(i)
        t = roots[i]
        val = F(1) if not i else Y(t) if i < 4 else X(t)

        def blk(n, der=False):
            if der:
                if i:
                    return [j * x ** (j - 1) if j else F(0) for j in range(n + 1)]
                return [F(int(j == n - 1)) for j in range(n + 1)]
            return [x ** j * y ** (n - j) for j in range(n + 1)]

        def norm(der):
            H = val if not h else F(0)
            return blk(9, der) + [-H * z for z in blk(5, der)] + [H * H * z for z in blk(1, der)]
        yield norm(False)
        if pairs:
            yield ([F(0)] * 10 + blk(5) + [-pairs[0] * val * z for z in blk(1)])
            if pairs[0] != 1:
                yield norm(True)

def maximal(r, reverse=False):
    """Bareiss elimination over the function field, with row exchanges.
    The outputs are minors up to sign, valid also where pivots vanish.
    """
    mat = list(rowgen(r))
    if reverse:
        mat.reverse()
    prev = F(1)
    for k in range(17):
        j = next((j for j in range(k, len(mat)) if mat[j][k]))
        mat[k], mat[j] = (mat[j], mat[k])
        p = mat[k][k]
        h = prev.inv()
        for i in range(k + 1, len(mat)):
            t = mat[i][k]
            for j in range(k + 1, 18):
                mat[i][j] = (p * mat[i][j] - t * mat[k][j]) * h
        prev = p
    minors = [mi[-1] for mi in mat[17:]]
    if r['reflection'] and not reverse:
        assert [bool(v) for v in minors] == [False, True, True, True]
    return minors

if __name__=="__main__":
    print("Row order of (54).")
    check(maximal,[421,348,449,449,366,344,339])
    print("Reversed input rows before pivot selection.")
    check(lambda r: maximal(r, reverse=True), [399,358,430,430,361,348,338])
