"""Exact verifier for root sums of contrasts of five forms, with a mark at infinity."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
import json
from pathlib import Path

LETTERS = 'ABCDEFGHIJKLMNO'
SPLITS = tuple((i,) for i in range(5)) + tuple(combinations(range(5), 2))
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled.")


@lru_cache(None)
def symmetries(profile):
    out = []
    for perm in permutations(range(5)):
        idx = [SPLITS.index(tuple(sorted(perm[j] for j in s))) for s in SPLITS]
        if all(profile[k] == profile[v] for k, v in enumerate(idx)):
            new = ''.join(LETTERS[k] for k in idx)
            out.append(str.maketrans(LETTERS + LETTERS.lower(), new + new.lower()))
    return out


def orbit(profile, word):
    images = set()
    for tab in symmetries(profile):
        w = word.translate(tab)
        for s in (w, w[::-1]):
            j = s.upper().index('A')
            t = s[j:] + s[:j].swapcase()
            images.add(t if t[0] == 'A' else t.swapcase())
    return images


def verify(profile, word, pole, terms):
    """Each term is nonpositive. The total must vanish, with some strict term."""
    n = len(word)
    assert type(pole) is int and 0 <= pole < n
    assert len(profile) == 15 and sum(map(int, profile)) == 19
    assert all(c.upper() in LETTERS for c in word)
    missing = {s: int(k) - word.upper().count(s) for s, k in zip(LETTERS, profile)}
    assert all(k >= 0 and k % 2 == 0 for k in missing.values())
    # Read from the pole to its antipode, a full turn of the projective line.
    turn = (word + word.swapcase())[pole:pole+n+1]
    assert turn[-1] == turn[0].swapcase()
    coeff = Counter()
    strict = False
    for weight, tag in terms:
        assert type(weight) is int and weight > 0
        if type(tag) is int:
            assert 0 <= tag < n and 0 < (tag-pole) % n < n-1
            coeff[tag] += weight
            coeff[(tag+1) % n] -= weight
            strict = True
            continue
        v, side = tag
        assert len(v) == 5 and all(type(u) is int for u in v) and sum(v) == 0
        assert type(side) is int and side in (-1, 1)
        value = {s: sum(v[k] for k in group) for s, group in zip(LETTERS, SPLITS)}
        lead = value[turn[0].upper()]
        assert lead
        scale = side * weight
        # Four independent coefficient variables suffice after subtracting F_5.
        for k, u in enumerate(v[:4]):
            coeff['sigma'+str(k)] += Fraction(scale*u, lead)
        degree = 9
        for s, m in zip(LETTERS, profile):
            if not value[s]:
                degree -= int(m)
                if missing[s]:
                    coeff['hidden'+s] -= scale
        # Remove the forced factors by flipping at every invisible odd mark.
        forced_sign = 1
        samples = []
        for k, c in enumerate(turn):
            x = value[c.upper()]
            if x:
                sign = (1 if x > 0 else -1) * (1 if c.isupper() else -1)
                samples.append((k, sign * forced_sign))
            else:
                coeff[(pole+k) % n] -= scale
                forced_sign *= -1
        changes = [(i, j) for (i, a), (j, b) in zip(samples, samples[1:]) if a != b]
        assert len(changes) == degree
        for i, j in changes:
            endpoint = j if side == 1 else i
            assert 0 < endpoint < n
            coeff[(pole+endpoint) % n] -= scale
            strict = True
    assert strict and not any(coeff.values()), coeff
    return True


def verify_all(rows, records):
    assigned = {}
    for number, profile, word, targets, pole, terms in records:
        assert type(number) is int and 1 <= number <= len(rows)
        assert tuple(rows[number-1]) == (profile, word)
        assert number in targets and all(type(k) is int for k in targets)
        images = orbit(profile, word)
        assert [i for i, (p, w) in enumerate(rows, 1) if p == profile and w in images] == targets
        assert verify(profile, word, pole, terms)
        for k in targets:
            assert k not in assigned
            assigned[k] = number
    return assigned


if __name__ == '__main__':
    import sys
    data = Path(__file__).resolve().parents[1] / 'data'
    words = Path(sys.argv[1]) if len(sys.argv) > 1 else data / 'survivors.txt'
    sums = Path(sys.argv[2]) if len(sys.argv) > 2 else data / 'vieta.jsonl'
    rows = [tuple(s.split()) for s in words.read_text(encoding='ascii').splitlines()]
    records = [json.loads(s) for s in sums.read_text(encoding='ascii').splitlines()]
    result = verify_all(rows, records)
    print('Verified', len(records), 'root-sum certificates covering', len(result), 'orders.')
    print(sorted(Counter(rows[i-1][0] for i in result).items()))
