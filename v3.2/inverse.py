"""Recover compatible infinite histories and initial-class multiplicities.

Inputs are promised snapshots from the GST v3.1 family, at a known update
t >= 30. Supply the cyclic array of octal digits in either orientation.
Uses only the Python standard library.
"""
from argparse import ArgumentParser
from math import comb
from v30_model import read


def budget(N, m):
    """Slack after one minimum gap of 44 and m-1 gaps of 32."""
    if N < 76 or m < 1:
        raise ValueError('Require N >= 76 and at least one gap')
    upper = 2 * ((N - 31) // 2)
    return (upper - 44 - 32 * (m - 1)) // 2


def base(i):
    return 32 + 22 * i


def alphabet(N, t):
    if t < 30:
        raise ValueError('Require t >= 30')
    return 1 + min(budget(N, 1), max(0, (t - 54) // 2))


def weights(N, m, t, suffix):
    """Map first-gap excess d to initial-class multiplicity for one word orbit."""
    B = budget(N, m)
    ell = m - len(suffix)
    if t < 30 or B < 0 or ell < 0:
        raise ValueError('Invalid time, packet count or suffix length')
    if any(not 0 <= b <= B for b in suffix) or any(a > b for a, b in zip(suffix, suffix[1:])):
        raise ValueError('Unordered or out-of-budget suffix')
    if suffix and base(ell + 1) + 2 * suffix[0] <= t:
        raise ValueError('Suffix begins with a completed encounter')
    if ell == 0:
        return {suffix[0]: 1}
    cap = min(suffix[0] if suffix else B, (t - base(ell)) // 2)
    if cap < 0:
        raise ValueError('Completed prefix is infeasible')
    return {d: comb(cap - d + ell - 1, ell - 1) for d in range(cap + 1)}


def snapshot_weights(row, t):
    """Return {None or (first gap, same lane): number of initial graph classes}."""
    if len(row) < 76 or t < 30:
        raise ValueError('Require N >= 76 and t >= 30')
    _, _, _, word, schedule = read(list(row))
    if len(word) == 1:
        return {None: 1}
    suffix = []
    for i, relative in enumerate(schedule[1:], start=1):
        if relative is not None:
            excess = t + relative + 20 - base(i)
            if excess % 2:
                raise ValueError('Time inconsistent with snapshot')
            suffix.append(excess // 2)
    same = word[0] == word[1]
    return {(44 + 2*d, same): count for d, count in
            weights(len(row), len(word)-1, t, suffix).items()}


def observed(history, t):
    if history is None or t < history[0] - 13:
        return None
    return history


def symbol(history, N, t):
    """Symbol determined solely by the observed history at t."""
    history = observed(history, t)
    if history is None:
        return 0
    return ((history[0] - 44) // 2) % alphabet(N, t)


if __name__ == '__main__':
    from v30_model import start, jump
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--time', type=int, default=98)
    parser.add_argument('--snapshot', help='cyclic octal digit string; default is a three-packet example')
    args = parser.parse_args()
    row = ([int(x, 8) for x in args.snapshot] if args.snapshot else
           jump(start(120, (1, 2, 4), (44, 32)), args.time))
    for history, count in snapshot_weights(row, args.time).items():
        print(history, count)
    print('Worst-case alphabet size at this N and t:', alphabet(len(row), args.time))
