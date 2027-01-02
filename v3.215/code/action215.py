"""Finite exact comparison of the actual certificate actions with (41).

The formal side calls seed215.action, and also grid215.column on its domain.
The other side uses (42) and the eigenvalues of D and E on X^i Y^l. It
does not use the pair differentiation rules (46) or divide by d. All
truncated polynomials are integer dictionaries with a common layer scale.
"""
from collections import Counter, defaultdict
from functools import cache
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
run_path(str(HERE / "limit.py"))
seed = run_path(str(HERE / "seed215.py"))
grid = run_path(str(HERE / "grid215.py"))


def templates():
    """Expand (49) with symbolic m,p just once for each input and step."""
    u, b, C, H, m, p = (seed[name] for name in ("u", "b", "C", "H", "m", "p"))
    inputs = [(k-t, t, h) for k in range(3) for t in range(k+1) for h in (0, 1)]
    assert inputs == grid["basis"](2)
    for key in inputs:
        i, t, h = key
        f = u**i * b**t * (C, H)[h]
        for step in range(4):
            for letter in "LTF":
                g = seed["action"](f, 2*m + step, letter)
                terms = []
                for (a, q, c, e, s, v), coeff in seed["s"].Poly(g, u, b, C, H, m, p,
                                                              domain="ZZ").terms():
                    assert c+e == 1
                    terms.append(((a, q, e), int(coeff), s, v))
                yield key, step, letter, terms


def accumulate(out, f, scale, p, dx=0, dy=0):
    for (i, l), value in f.items():
        if i+dx <= p and l+dy <= p:
            out[i+dx, l+dy] += scale * value


def clean(out):
    return {k: v for k, v in out.items() if v}


def direct(f, p, w, letter):
    """Act on individual X,Y monomials by (41), truncating both indices."""
    out = defaultdict(int)
    for (i, l), a in f.items():
        if letter == "L":
            constant, x, y, square = i-l, -w, w, 0
        elif letter == "T":
            constant, x, y, square = 2*w+4*(i+l), -12*(i-l), 12*(i-l), 6*w-16*p
        else:
            assert letter == "F"
            constant, x, y, square = 2, 4, 4, -2
        for dx, dy, c in ((0, 0, constant), (1, 0, x), (0, 1, y),
                          (2, 0, square), (1, 1, -2*square), (0, 2, square)):
            if i+dx <= p and l+dy <= p:
                out[i+dx, l+dy] += c*a
    return clean(out)


def layer(p, m, cases, counts):
    # Both vectors carry the scale p*(P!)^2. It clears i! (P)_i and p in (42).
    P = p-m
    C, H = {}, defaultdict(int)
    for i in range(P+1):
        a = (-4*p*p)**i * (factorial(P)//factorial(i)) * factorial(P-i)
        C[m+i, m+i] = p*a
        H[m+i, m+i] = -i*a
    accumulate(H, C, 1, p, 1, 0)
    accumulate(H, C, 1, p, 0, 1)
    pair = C, clean(H)
    if m == p:
        assert pair == ({(p, p): p}, {})

    @cache
    def product(a, n, h):
        # u^a d^n times the h-th member of the pair.
        if not a and not n:
            return pair[h]
        v = product(a-1, n, h) if a else product(a, n-1, h)
        out = defaultdict(int)
        accumulate(out, v, 1, p, 1, 0)
        accumulate(out, v, 1 if a else -1, p, 0, 1)
        return clean(out)

    for key, step, letter, terms in cases:
        j = 2*m+step
        col = defaultdict(int)
        for index, coeff, s, v in terms:
            col[index] += coeff * m**s * p**v
        info = p, m, key, j, letter
        if letter != "T" or j % 2 == 0:
            assert clean(col) == grid["column"](m, p, j, {key: 1}, letter), info
            counts["grid"] += 1

        i, t, h = key
        f = product(i, 2*t + j%2, h)
        expected = direct(f, p, 5+j, letter)
        r = (j + (1 if letter == "L" else 2)) % 2
        out = defaultdict(int)
        for (a, q, e), coeff in col.items():
            accumulate(out, product(a, 2*q+r, e), coeff, p)
        assert clean(out) == expected, info
        counts[j%2, letter] += 1
        counts["nonzero"] += bool(f)
        counts["endpoint"] += m == p

        # Negative controls on nonzero inputs. Omit the C contribution
        # of D(H) for L, the parity term 4r for odd T, or 4u for F.
        if (p, m, key) == (6, 1, (0, 0, 1)) and step in (0, 1):
            if letter == "L":
                accumulate(out, product(0, step+1, 0), -1, p)
            elif letter == "T" and step:
                accumulate(out, f, -4, p)
            elif letter == "F":
                accumulate(out, product(1, step, 1), -4, p)
            else:
                continue
            assert clean(out) != expected, info
            counts["controls"] += 1
    product.cache_clear()
    counts["layers"] += 1


if __name__ == "__main__":
    cases = list(templates())
    assert len(cases) == 12*4*3
    counts = Counter()
    for p in range(3, 13):
        for m in range(p+1):
            layer(p, m, cases, counts)
    assert counts["layers"] == 85 and counts["endpoint"] == 1440
    assert counts["nonzero"] == 9360
    assert all(counts[r, op] == 2040 for r in (0, 1) for op in "LTF")
    assert counts["grid"] == 10200 and counts["controls"] == 5
    print("Exact (49) versus (41), 3 <= p <= 12, 0 <= m <= p, 85 layers")
    print("12 inputs from (48), j = 2m+s for s in {0,1,2,3}, both parities")
    print("12240 ring checks, 2040 per operator and parity, 1440 at m=p")
    print("Checks on nonzero inputs", counts["nonzero"])
    print("10200 formal comparisons with grid215 (T at even offsets only)")
    print("Omitted-term controls detected", counts["controls"])
    print("PASS")
