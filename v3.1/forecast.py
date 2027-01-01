"""GST v3.1: exact counts after a second arrival is detected.

The observer has radius 31 and root column 3. N >= 76. Its observations
through update 30 agree with one arrival. D is the first gap; same says
whether the first two packets have the same lane. No probabilities assigned.
"""
from math import comb
import argparse


def upper(N):
    assert isinstance(N, int) and N >= 76
    return 2 * ((N - 31) // 2)


def parameters(N, D):
    U = upper(N)
    assert isinstance(D, int) and D % 2 == 0 and 44 <= D <= U
    return U


def word_factor(p, same):
    assert p >= 0 and isinstance(same, bool)
    return (3 ** p + 1) // 2 if same else 3 ** p


def profiles(N, D):
    U = parameters(N, D)
    for p in range(1, (U - D) // 32 + 1):
        yield p, (U - D - 32 * p) // 2


def initial_count(N, D, same):
    return 1 + sum(word_factor(p, same) * comb(B + p, p)
                   for p, B in profiles(N, D))


def suffix_count(p, B, D, t):
    """Distinct hidden schedules at one absolute update, per lane word."""
    assert p >= 1 and B >= 0
    A = lambda r: D + 10 + 22 * r
    total = int(t >= A(p))
    for r in range(1, p + 1):
        if r > 1 and t < A(r - 1):
            continue
        v = max(0, (t - A(r)) // 2 + 1)
        length = p - r + 1
        if v <= B:
            total += comb(B - v + length, length)
    return total


def future_count(N, D, same, t):
    parameters(N, D)
    assert t >= D - 13
    return 1 + sum(word_factor(p, same) * suffix_count(p, B, D, t)
                   for p, B in profiles(N, D))


def remaining_values(N, D, h):
    """Set of possible remaining times, with no multiplicity convention."""
    parameters(N, D)
    assert h >= D - 13
    values = {max(0, D + 10 - h)}
    for p, B in profiles(N, D):
        values.update(max(0, D + 10 + 22 * p + 2 * b - h)
                      for b in range(B + 1))
    return sorted(values)


def history_classes(N, h):
    assert h >= 30
    K = (upper(N) - 44) // 2 + 1
    revealed = max(0, min(K, (h - 31) // 2 + 1))
    return 1 + 2 * revealed


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('N', type=int, nargs='?', default=120)
    parser.add_argument('D', type=int, nargs='?', default=44)
    parser.add_argument('--different', action='store_true')
    parser.add_argument('--times', type=int, nargs='+', default=[31, 54, 76, 78, 80, 88, 98])
    a = parser.parse_args()
    same = not a.different
    print('initial class size:', initial_count(a.N, a.D, same))
    for t in a.times:
        print(t, future_count(a.N, a.D, same, t), remaining_values(a.N, a.D, t))
