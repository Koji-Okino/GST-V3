"""Check an explicit sum without generating a basis or solving a linear system.

All indices are positions in the original signed word.  Monomials are tuples
of unordered pairs of positions.  Invalid certificates raise ValueError.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations

LETTERS = "ABCDEFGHIJKLMNO"
SPLIT = dict(zip(LETTERS, [(i,) for i in range(5)] + list(combinations(range(5), 2))))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sign(k):
    return -1 if k % 2 else 1


def vector(letter):
    s = SPLIT[letter]
    return tuple(int(k in s) - int(4 in s) for k in range(4))


VECTORS = {s: vector(s) for s in LETTERS}


def value(coeffs, v):
    a, b, c, d = v
    aa, ab, ac, ad, bb, bc, bd, cc, cd, dd = coeffs
    return (a*(aa*a + ab*b + ac*c + ad*d) + b*(bb*b + bc*c + bd*d)
            + c*(cc*c + cd*d) + dd*d*d)


def gradient(coeffs, letter):
    """Polarization and extension to a translation-invariant five-vector."""
    v = VECTORS[letter]
    q = value(coeffs, v)
    g = []
    for k in range(4):
        step = tuple(int(k == t) for t in range(4))
        moved = tuple(x+y for x, y in zip(v, step))
        g.append(value(coeffs, moved) - q - value(coeffs, step))
    return tuple(g + [-sum(g)])


@lru_cache(maxsize=8192)
def orientation(profile, word, j, a, b):
    """Sign of E_j when the gradient is T_ab, computed from residual signs."""
    difference = {s: int(a in v) - int(b in v) for s, v in SPLIT.items()}
    degree = 9 - sum(int(n) for s, n in zip(LETTERS, profile) if not difference[s])
    require(degree >= 0 and difference[word[j].upper()] == 0, "invalid tangent")
    # Normalize all split factors positive at the start of the half-turn.
    # At visible marks divide the difference sign by the forced signs.
    factor = 1
    samples = []
    for i, c in enumerate(word):
        f = difference[c.upper()]
        if f:
            samples.append((i, f * sign(c.islower()) * factor))
        else:
            factor *= -1
        if i == j:
            after = factor
    require(samples, "no visible samples")
    # Extend the residual signs across the two ends of the half-turn.
    samples.append((samples[0][0] + len(word), samples[0][1] * sign(degree)))
    changes = sum(x != y for (_, x), (_, y) in zip(samples, samples[1:]))
    require(changes == degree, "unsaturated residual")
    samples.insert(0, (samples[-2][0] - len(word), samples[-2][1] * sign(degree)))
    left = next(x for i, x in reversed(samples) if i < j)
    right = next(x for i, x in samples if i > j)
    require(left == right, "a forced residual root lies in the tangent gap")
    # At the simple invisible mark the derivative has the outgoing sign.
    tangent = after * left
    return sign(j) * sign(word[j].islower()) * tangent


def verify(p, w, degree, terms):
    """Verify a single degree-one or degree-two certificate, with integer arithmetic."""
    require(type(p) is str and len(p) == 15 and p.isascii() and p.isdigit()
            and sum(map(int, p)) == 19, "invalid profile")
    require(type(w) is str and w and all(c in LETTERS + LETTERS.lower() for c in w),
            "invalid word")
    require(type(degree) is int and degree in (1, 2), "invalid degree")
    word = w.upper()
    missing = {s: int(n) - word.count(s) for s, n in zip(LETTERS, p)}
    require(all(n >= 0 and n % 2 == 0 for n in missing.values()), "invalid marks")
    hidden = [s for s in LETTERS if missing[s]]
    use = {i for i, s in enumerate(word) if not missing[s]}

    def check_index(i):
        require(type(i) is int and i in use, "invalid simple index")

    def variable(i, k):
        check_index(i)
        check_index(k)
        require(i != k, "diagonal variable")
        return (min(i, k), max(i, k))

    total = Counter()
    strict = False
    for term in terms:
        require(isinstance(term, (list, tuple)) and term, "invalid term")
        if term[0] == "C":
            require(degree == 2 and len(term) == 7, "invalid crossing")
            _, a, b, c, d, r, weight = term
            for i in (a, b, c, d):
                check_index(i)
            require(a < b < c < d and type(r) is int and r in (0, 1), "crossing order")
            require(type(weight) is int and weight > 0, "crossing weight")
            plus = ((a, b), (c, d)) if r == 0 else ((a, d), (b, c))
            total[plus] += weight
            total[((a, c), (b, d))] -= weight
            strict = True
            continue
        require(len(term) == 4 and term[0] in ("Q", "D"), "invalid quadric term")
        kind, j, coeffs, mult = term
        check_index(j)
        require(isinstance(coeffs, (tuple, list)) and len(coeffs) == 10
                and all(type(k) is int for k in coeffs), "invalid coefficients")
        require(isinstance(mult, (tuple, list)) and len(mult) == 2*(degree-1),
                "multiplier degree")
        extra = (variable(*mult),) if mult else ()
        require(all(value(coeffs, VECTORS[s]) == 0 for s in hidden), "hidden value")
        g = gradient(coeffs, word[j])
        nz = [i for i, x in enumerate(g) if x]
        if kind == "Q":
            require(not nz, "nonzero gradient")
        else:
            require(len(nz) == 2, "gradient is not an edge difference")
            a, b = nz
            require(g[a] == -g[b] and g[a]*orientation(p, w, j, a, b) > 0,
                    "wrong tangent orientation")
            strict = True
        require(value(coeffs, VECTORS[word[j]]) == 0, "nonzero value at anchor")
        for i in use:
            if i != j:
                key = tuple(sorted((variable(i, j),) + extra))
                total[key] += sign(i + (i > j)) * value(coeffs, VECTORS[word[i]])
    require(all(x <= 0 for x in total.values()), "positive coefficient")
    require(strict or any(total.values()), "trivial equality")
    return True
