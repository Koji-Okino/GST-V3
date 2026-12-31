"""Exact sign-variation test on each quartet. All residual edges use i < j."""
from functools import lru_cache
from itertools import combinations, product

EDGES = tuple(i+j for i, j in combinations("12345", 2))
SPLITS = tuple("12345") + EDGES
EPS = (1, -1, 1)


@lru_cache(maxsize=54)
def rules(p, q):
    """Check polynomial degrees, including the nonvanishing criterion."""
    m = dict(zip(EDGES, map(int, p[5:])))
    degrees = dict(zip(EDGES, map(int, q)))
    result = []
    for a, b, c, d in combinations("12345", 4):
        matches = ((a+b, c+d), (a+c, b+d), (a+d, b+c))
        h, = {sum(2*m[e] + degrees[e] for e in M) for M in matches}
        total = sum(m[e] for M in matches for e in M)
        if 2*total <= h or 2*h-2 < total:
            raise ValueError("Wronskian degree hypotheses fail")
        result.append((matches, 2*h-2-total))
    return degrees, result


def fits(signs, degree):
    """Count changes, including closure on the homogeneous lift."""
    if not signs:
        return True
    closing = signs[0] * (-1)**degree
    return sum(a != b for a, b in zip(signs, signs[1:] + [closing])) <= degree


def extensions(known, slots, degree):
    """All signs at these slots consistent with the visible samples."""
    for extra in product((-1, 1), repeat=len(slots)):
        samples = dict(known)
        samples.update(zip(slots, extra))
        if fits([samples[i] for i in sorted(samples)], degree):
            yield extra


def accepts(p, q, w):
    """Keep the word if each quartet has a feasible assignment of signs."""
    degrees, tests = rules(p, q)
    labels = [SPLITS[ord(c.upper())-65] for c in w]
    known = {e: {} for e in EDGES}
    for e in EDGES:
        # All split factors start positive. Each invisible visit flips
        # the sign of the prescribed product dividing the difference.
        sign = 1
        for i, A in enumerate(labels):
            value = int(e[0] in A) - int(e[1] in A)
            if value:
                known[e][i] = sign * value * (1 if w[i].isupper() else -1)
            else:
                sign = -sign

    for matches, degree in tests:
        role = {e: j for j, M in enumerate(matches) for e in M}
        hits = [i for i, A in enumerate(labels) if A in role]
        if len(hits) <= degree:
            continue
        choices = []
        for j, (e, f) in enumerate(matches):
            slots = [i for i in hits if role[labels[i]] == j]
            # The next matching has two visible differences at every slot.
            k = (j+1) % 3
            g, h = matches[k]
            fixed = [EPS[j] * EPS[k] * known[g][i] * known[h][i] for i in slots]
            options = {tuple(x*y*z for x, y, z in zip(s, t, fixed))
                       for s, t in product(extensions(known[e], slots, degrees[e]),
                                           extensions(known[f], slots, degrees[f]))}
            choices.append([dict(zip(slots, opt)) for opt in options])
        # The sign of the derivative of the product of matching factors
        # alternates at its recorded crossings, up to one global sign.
        for A, B, C in product(*choices):
            signs = {**A, **B, **C}
            if fits([(-1)**j * signs[i] for j, i in enumerate(hits)], degree):
                break
        else:
            return False
    return True
