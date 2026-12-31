"""Integer winding calculation. A word passes if each test admits a placement."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EDGES = [''.join(e) for e in combinations('12345', 2)]
S = list('12345') + EDGES
if not __debug__:
    raise RuntimeError('Enable assertions')


def degrees(profile):
    D = dict(zip(S, map(int, profile)))
    return {e: 9-sum(D[t] for t in S if len(set(e) & set(t)) != 1) for e in EDGES}


def slots(letters, word, edge, q):
    """One list of elementary gaps per simple root. None means we skip the edge."""
    if not q:
        return ()
    s, v = 1, []
    for i, (split, c) in enumerate(zip(letters, word)):
        x = int(edge[0] in split) - int(edge[1] in split)
        if x:
            v.append((i, x*s*(1 if c.isupper() else -1)))
        else:
            s = -s
    if not v:
        return None
    n = len(word)
    end = (v[0][0]+n, v[0][1]*(-1)**q)
    windows = [tuple(k % n for k in range(i, j))
               for (i, r), (j, t) in zip(v, v[1:]+[end]) if r != t]
    assert len(windows) <= q and (q-len(windows)) % 2 == 0
    return tuple(windows) if len(windows) == q else None


@lru_cache(None)
def cases(profile):
    D = dict(zip(S, map(int, profile)))
    q = degrees(profile)
    out = []
    for a, b, c, d in combinations('12345', 4):
        M = ((a+b, c+d), (a+c, b+d), (a+d, b+c))
        assert len({sum(2*D[e]+q[e] for e in pair) for pair in M}) == 1
        for i, j in combinations(range(3), 2):
            P, Q, T = M[i], M[j], M[3-i-j]
            r = sum(q[e] for e in P+Q)
            if not r:
                continue
            assert r % 2 == 0
            m, h = [sum(D[e] for e in pair) for pair in (P,T)]
            out.append((r, a+b+c+d, P, Q, T, m, h))
    return sorted(out)


def patterns(letters, P, Q, T, windows):
    """Keep both colourings if there is no marked T. Start on entering a cut."""
    marks = ['P' if c in P else 'Q' if c in Q else 'T' if c in T else '' for c in letters]
    bins = [(t, positions) for e, t in zip(P+Q, 'aabb') for positions in windows[e]]
    for places in product(*(s for t, s in bins)):
        gaps = {}
        for i, (t, s) in zip(places, bins):
            gaps[i] = gaps.get(i, '') + t
        choices = [sorted(set(permutations(s))) for s in gaps.values()]
        for perm in product(*choices):
            extra = dict(zip(gaps, map(''.join, perm)))
            v = ''.join(c+extra.get(i, '') for i, c in enumerate(marks))
            # One of the first two endpoints enters a cut.
            for k in [i for i, c in enumerate(v) if c in 'ab'][:2]:
                z = v[k:] + v[:k]
                if not any('T' in part for part in z.replace('b','a').split('a')[1::2]):
                    yield z


@lru_cache(maxsize=50000)
def count(z, m, h):
    """Return the angle, two capacities, target counts, changes, remainders, and pass flag."""
    assert z[0] in 'ab' and (z.count('a')+z.count('b')) % 2 == 0
    p = t = 1  # signs of P,Q
    phase = delta = 0  # phase in pi/2, cut argument change in pi/4
    used, chg, prev = [0,0], [0,0], [0,0]

    def see(u, v):
        for i, sign in enumerate((u, v)):
            if sign:
                chg[i] += prev[i] == -sign
                prev[i] = sign

    for e in z:
        a = e == 'a'
        if phase % 2 == 0:
            y = t*(1-phase)  # sign of the real square root times Q
            if e in 'ab':
                see(y,-y) if a else see(p,p)
                prev = [0,0]  # close this real arc
                phase = (phase + (1 if a else -1)) % 4
                j = t*(2-phase)
                delta += (-1 if a else 1)*p*j
            elif e == 'P':
                see(y,-y)
                p = -p
            elif e == 'Q':
                see(p,p)
                t = -t
            else:
                assert e == 'T'
                k = int(y == p)
                used[k] += 1
                see(p if k else 0, 0 if k else p)
        else:
            j = t*(2-phase)  # sign of the imaginary part on this cut
            if e in 'ab':
                delta += (1 if a else -1)*p*j
                phase = (phase + (1 if a else -1)) % 4
                y = t*(1-phase)
                see(y,-y) if a else see(p,p)
            elif e == 'P':
                delta += 2*p*j
                p = -p
            else:
                assert e == 'Q'
                delta -= 2*p*j
                t = -t
    y = t*(1-phase)
    assert p == y == (-1)**m
    see(y,-y) if z[0] == 'a' else see(p,p)
    twice = 2*m + z.count('a')
    assert (2*twice + delta) % 4 == 0
    caps = [(2*twice + s*delta)//4 for s in (1,-1)]
    room = [k-2*u-v for k,u,v in zip(caps,used,chg)]
    hidden = h-sum(used)
    assert min(caps) >= 0 and all(x % 2 == 0 for x in room)
    assert hidden >= 0 and hidden % 2 == 0
    ok = min(room) >= 0 and sum(x//4 for x in room) >= hidden//2
    return (delta, *caps, *used, *chg, *room, ok)


def test(p, w):
    letters = [S[ord(c.upper())-65] for c in w]
    windows = {e: slots(letters, w, e, q) for e,q in degrees(p).items()}
    for r, quartet, P, Q, T, m, h in cases(p):
        if any(windows[e] is None for e in P+Q):
            continue
        tried = {}
        for z in patterns(letters, P, Q, T, windows):
            if z in tried:
                continue
            record = count(z, m, h)
            if record[-1]:
                break
            tried[z] = record[:-1]
        else:
            return (r, quartet, *P, *Q, *T, m, h), tried
    return None
