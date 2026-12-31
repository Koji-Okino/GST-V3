"""Verify mask counts through v3.154, including the extra rational exclusions."""
import limit
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
from pencils154 import WORDS

DATA = Path(__file__).resolve().parents[1] / 'data'
LABELS = tuple('12345') + tuple(''.join(c) for c in combinations('12345', 2))
ALL_EVEN = '000002222222220'
UNIQUE = {'210001211333010': ('25',), '211001111003133': ('25', '35')}
EXAMPLE = ('12', '13', '15', '24', '35')
STAGES = ('initial', 'planes and quadrics', 'including cubics', 'real root',
          'v3.153', 'v3.154 real', 'v3.154 rational candidates')
CASES = {w: c for c, w in WORDS.items()}
BEFORE = {'A': [0,32], 'B': [0,8,16], 'C': [0,1,2,3,4,8,9,10,11,12],
          'D': [0,1,2,4,6,8,9,10,12]}
AFTER = {'A': [32], 'B': [0,8,16], 'C': [3,4,8], 'D': [6]}
SPLITS = {'A': [('35',)], 'B': [(),('34',),('35',)],
          'C': [('15','25'),('35',),('45',)], 'D': [('25','35')]}
NONRATIONAL = {WORDS[c] for c in 'BCD'} | {'211001111003133'}


def lines(name, digest):
    raw = (DATA / name).read_bytes().replace(b'\r\n', b'\n')
    assert sha256(raw).hexdigest() == digest
    return raw.decode('ascii').splitlines()


def source():
    profiles = lines('profiles143.txt', 'a45245ac774eba243d424b990b6ce3081685ce012f90563924be989529d6a2ed')
    records = lines('allocations152.txt', '7e8b1a3e25d50be17c08e79bd913d04e298fca09031f3f1efe3e030de1e33867')
    pencils = lines('pencils152.txt', '38033fbb62b0b2e0d419efdc98e798f1916a9999b42b03862c3305f51f72e7d7')
    assert len(profiles) == len(set(profiles)) == 964 and len(records) == 62232
    table = defaultdict(dict)
    for record in records:
        w, m, a, b = record.split()
        m, a, b = int(m), int(a), int(b)
        assert m not in table[w] and 0 <= b <= a <= 1
        table[w][m] = (a, b)
    assert list(table) == profiles
    hist = Counter()
    centers = {}
    for row in pencils:
        w, center, d, pattern, degree = row.split()
        assert w in table and w not in centers
        assert int(w[LABELS.index(center)]) + int(d) == 9
        hist[(int(d), pattern, int(degree))] += 1
        centers[w] = (center, pattern)
    assert hist == {(6, '3322221', 3): 4, (6, '33321111', 2): 2,
                    (7, '4333111', 2): 1, (8, '444311', 2): 25}
    assert {w: c for w, (c, p) in centers.items() if p == '33321111'} == dict(zip(UNIQUE, ('24', '25')))
    assert {w: c for w, (c, p) in centers.items() if p == '3322221'} == {
        WORDS[k]: c for k,c in zip('ABCD', ('23', '35', '45', '45'))}
    assert len(NONRATIONAL) == 4 and NONRATIONAL <= set(profiles)
    print('Inverse centers by degree, mark weights and pencil degree:', sorted(hist.items()))
    return table, centers


def relabellings():
    for order in permutations('12345'):
        yield tuple(LABELS.index(''.join(sorted(order[int(k)-1] for k in b))) for b in LABELS)


def nonreal(bits, m):
    return tuple(LABELS[i] for j, i in enumerate(bits) if (m >> j) & 1)


def levels(w, bits, m, ab):
    a, b = ab
    real = b and m.bit_count() < 9
    prior = real and (w not in UNIQUE or nonreal(bits, m) == UNIQUE[w])
    current = prior and (w not in CASES or m in AFTER[CASES[w]])
    return (1, a, b, real, prior, current, current and w not in NONRATIONAL)


def run():
    table, centers = source()
    actions = list(relabellings())
    assert len(set(actions)) == 120
    fixed, direct, burnside = (Counter() for _ in range(3))
    minima = [Counter() for _ in STAGES]
    by_real = [Counter() for _ in STAGES]
    by_orbit = [Counter() for _ in STAGES]
    minimum, patterns, sizes = [], Counter(), Counter()
    canonical = set()
    for w, rows in table.items():
        # Distinct representatives modulo the entire symmetric group.
        canonical.add(min(''.join(w[i] for i in g) for g in actions))
        assert len(w) == 15 and set(w) <= set('0123') and sum(map(int, w)) == 18
        bits = [i for i, z in enumerate(w) if int(z) >= 2]
        G = [g for g in actions if all(w[g[i]] == z for i, z in enumerate(w))]
        assert list(rows) == list(range(1 << len(bits)))
        flags = {m: levels(w, bits, m, ab) for m, ab in rows.items()}
        # Direct enumeration uses the action on set bits of a single mask.
        powers = [[1 << bits.index(g[i]) for i in bits] for g in G]
        orbits = {}
        for m, f in flags.items():
            image = {sum(n for j, n in enumerate(p) if (m >> j) & 1) for p in powers}
            assert m in image and all(flags[k] == f for k in image)
            if m == min(image):
                orbits[m] = len(image)
        assert sum(orbits.values()) == len(rows)
        # Burnside uses a separate fixed-set test on the fifteen original positions.
        sets = {m: frozenset(i for j, i in enumerate(bits) if (m >> j) & 1) for m in rows}
        fixed_sums = Counter()
        for g in G:
            for m, active in sets.items():
                if all(g[i] in active for i in active):
                    for stage, ok in enumerate(flags[m]):
                        fixed_sums[stage] += ok
        for stage in range(len(STAGES)):
            passing = [m for m in rows if flags[m][stage]]
            reps = [m for m in orbits if flags[m][stage]]
            assert bool(passing) == (stage != 6 or w not in NONRATIONAL)
            assert fixed_sums[stage] == len(G)*len(reps)
            assert sum(orbits[m] for m in reps) == len(passing)
            fixed[stage] += len(passing)
            direct[stage] += len(reps)
            burnside[stage] += fixed_sums[stage] // len(G)
            if not passing:
                continue
            minima[stage][min(18-2*m.bit_count() for m in passing)] += 1
            by_real[stage].update(18-2*m.bit_count() for m in passing)
            by_orbit[stage].update(18-2*m.bit_count() for m in reps)
        # The remaining per-profile tables are over the reals.
        passing = [m for m in rows if flags[m][5]]
        reps = [m for m in orbits if flags[m][5]]
        if w in CASES:
            case = CASES[w]
            perms = [''.join(LABELS[k] for k in g[:5]) for g in G]
            assert perms == (['12345','13245'] if case == 'D' else ['12345'])
            prior = [m for m in rows if flags[m][4]]
            old_reps = [m for m in orbits if flags[m][4]]
            assert prior == BEFORE[case] and passing == AFTER[case] == reps
            assert len(old_reps) == (7 if case == 'D' else len(prior))
            assert [nonreal(bits, m) for m in passing] == SPLITS[case]
            print(case, w, 'stabilizer', perms, 'old masks', prior, 'real masks', passing)
            print(case, 'fixed labels, orbits', (len(prior),len(old_reps)), '->',
                  (len(passing),len(reps)), 'nonreal splits', SPLITS[case])
        if w in UNIQUE:
            assert len(passing) == len(reps) == len(G) == 1
            prior = sum(f[3] for f in flags.values())
            assert prior == (24 if w == '210001211333010' else 12)
            print(w, 'fixed labels before and after uniqueness:', prior, 1, 'retained mask:', reps[0])
        if w == ALL_EVEN:
            assert len(G) == 12 and len(passing) == 511
            m = next(m for m in passing if nonreal(bits, m) == EXAMPLE)
            assert (len(orbits), len(reps), m) == (74, 73, 299)
            assert 18-2*m.bit_count() == 8
            print('All-even profile. Stabilizer:', len(G), 'orbits before and after real root:',
                  len(orbits), len(reps), 'example mask:', m, 'passes.')
        for m in reps:
            if m.bit_count() != 8:
                continue
            real = [(LABELS[i], int(z)-2*(i in sets[m])) for i,z in enumerate(w)
                    if int(z)-2*(i in sets[m])]
            assert sum(k for _,k in real) == 2
            category = tuple(sorted(int(w[LABELS.index(k)]) for k,n in real))
            patterns[category] += 1
            sizes[category] += orbits[m]
            if len(real) == 1:
                assert w == ALL_EVEN and real[0][0] in ('23','35')
            fields = ','.join(f'{label}:{n}' for label,n in real)
            minimum.append(f'{w} {m} {orbits[m]} {fields}')
    assert len(canonical) == len(table) == 964
    assert [fixed[i] for i in range(7)] == [62232,54571,54549,54548,54514,54498,54490]
    assert direct == burnside == dict(enumerate([50358,43843,43823,43822,43788,43774,43766]))
    assert [hist.total() for hist in minima] == [964]*6+[960]
    for i, stage in enumerate(STAGES):
        print(stage, 'profiles, fixed labels, direct orbits, Burnside:', minima[i].total(), fixed[i], direct[i], burnside[i])
    assert patterns == {(2,):2, (1,1):14, (1,3):13}
    assert sizes == {(2,):9, (1,1):14, (1,3):13}
    profiles = {row.split()[0] for row in minimum}
    assert len(minimum) == 29 and len(profiles) == 28
    assert not profiles.intersection(centers)
    assert sorted(minima[2].items()) == list(zip(range(0,17,2), [1,27,88,260,343,177,54,10,4]))
    assert sorted(minima[3].items()) == list(zip(range(2,17,2), [28,88,260,343,177,54,10,4]))
    assert sorted(minima[4].items()) == list(zip(range(2,17,2), [28,88,260,342,177,53,11,5]))
    assert by_orbit[4][18] == by_real[4][18] == 957
    assert sorted(minima[5].items()) == list(zip(range(2,17,2), [28,88,260,342,177,52,12,5]))
    assert sorted(minima[6].items()) == list(zip(range(2,17,2), [28,88,260,342,177,52,9,4]))
    for i, fixed_counts, orbit_counts in [
        (4,[36,288,1587,5545,12109,16113,12553,5326,957],[29,208,1152,4165,9415,12926,10359,4577,957]),
        (5,[36,288,1587,5545,12109,16112,12547,5320,954],[29,208,1152,4165,9415,12925,10354,4572,954]),
        (6,[36,288,1587,5545,12109,16112,12544,5316,953],[29,208,1152,4165,9415,12925,10351,4568,953])]:
        assert sorted(by_real[i].items()) == list(zip(range(2,19,2),fixed_counts))
        assert sorted(by_orbit[i].items()) == list(zip(range(2,19,2),orbit_counts))
    for i in (4,5,6):
        print(STAGES[i], 'profiles by minimum real multiplicity:', sorted(minima[i].items()))
    for i in (4,5,6):
        print(STAGES[i], 'fixed labels by real multiplicity:', sorted(by_real[i].items()))
        print(STAGES[i], 'orbits by real multiplicity:', sorted(by_orbit[i].items()))
    print('Real multiplicity two. 28 profiles, 36 allocations, 29 orbits, no listed inverse center.')
    print('Weights of real splits, fixed labels and orbits:',
          [(k, sizes[k], patterns[k]) for k in sorted(sizes)])
    raw = ('\n'.join(minimum)+'\n').encode('ascii')
    assert (DATA/'minimum153.txt').read_bytes().replace(b'\r\n', b'\n') == raw
    print('Minimum table SHA-256:', sha256(raw).hexdigest())


if __name__ == '__main__':
    run()
