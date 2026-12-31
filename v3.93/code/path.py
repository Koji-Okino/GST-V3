"""Path obstruction, integer verification. Pass the v3.92 results/survivors.txt file."""
from collections import Counter
from itertools import product
from pathlib import Path
import sys

PROFILE = '111001122212212'
EXCHANGE = str.maketrans('BCFGHIKNLM', 'CBGFIHNKML')
if not __debug__:
    raise RuntimeError('Enable assertions')


def arc(word):
    w = word.upper()
    assert w.count('K') == w.count('N') == 1
    i = w.index('K')
    left, right = (w[i+1:] + w[:i]).split('N')
    pos = left if 'F' in left else right[::-1]
    assert all(pos.count(c) == 1 and w.count(c) == 1 for c in 'BCFG')
    assert all(pos[pos.index(k):].count(c) % 2 == 0 for k in 'FG' for c in 'HI')
    return pos


def order(pos):
    return ''.join(c for c in pos if c in 'BCFG')


def obstruction(pos):
    if any(pos[pos.index(k):].count('M') % 2 for k in 'FG'):
        return None
    # The inequalities below use only the positions of the four roots.
    b, c, f, g = (pos.index(k) for k in 'BCFG')
    if f < g < min(b, c): return 1
    if max(c, g) < f < b: return 2
    if g < b < f < c: return 3
    return None


def reason(word):
    s = arc(word)
    reflected = arc(word.upper().translate(EXCHANGE))
    assert reflected == s[::-1].translate(EXCHANGE)
    x, y = obstruction(s), obstruction(reflected)
    assert not (x and y)
    return x or y


def identities():
    # Polynomial interpolation on Cartesian grids. In the first two checks
    # each variable has degree <=5. In the last check the separate degree
    # bounds for z,u,v,a,m are 7,2,2,1,1, respectively. No division is used.
    for t, X, Y, L, M in product(range(6), repeat=5):
        H, I = X+t, Y+t
        W, S = H*I+X*Y, Y*H+X*I
        assert S == W-t*t
        assert H*W-X*S == t*I*(2*H-t)
        assert I*W-Y*S == t*H*(2*I-t)
        D = t*I*M-H*L
        # Quotients after cancellation of M or L, using W = LM.
        assert t*I*X*S-D*H*L-(H*L)**2+(t*I)**2*(2*H-t) == t*I*H*(W-L*M)
        assert H*Y*S+D*I*M-t*((I*M)**2-H**2*(2*I-t)) == H*I*(W-L*M)
    for z, u, v, a, m in product(range(8),range(3),range(3),range(2),range(2)):
        U, V = 1+u, 1+v
        h, alpha, k = z*z-1, (z-1)**2, z*z-z+1
        d = (2*z-1)*V-z
        # R = 2zV times the secant identity with both endpoint derivatives.
        # T = 2V times the Taylor identity at 1 with leading coefficient m.
        R = (4*z*V*(z*U-1)-z*h*(V+2*a*(1+2*v))
             -V*(4*(z*z*U-1)-2*h*(1+a)-h*U))
        T = 2*V*(z*U-1)-h*(V+2*a*(1+2*v))-2*h*h*V*m
        A = (z+1)*(V*u-2*a*d)-V*alpha
        B = (z+1)*(2*h*h*m*V-2*a*(alpha+2*k*v))-V*alpha*(z-1)
        C = 2*h*h*d*m-alpha*(u-v)-2*k*u*v
        assert R == (z-1)*A
        assert (z+1)*T+B == 2*z*A
        assert d*B-(z+1)*V*C == (alpha+2*k*v)*A


def check(words):
    identities()
    words = list(words)
    assert len(set(words)) == len(words) == 222
    brief = Counter()
    failed = {}
    for w in words:
        s = arc(w)
        if any(s[s.index(k):].count(c) % 2 for c in 'LM' for k in 'FG'):
            brief[s] += 1
        r = reason(w)
        if r:
            failed[w] = r
    assert brief == {'GOMLBFALMOC': 2, 'BOLMAGCMLOF': 2}
    counts = Counter(order(arc(w)) for w in failed)
    assert counts == {'FGBC':10,'BCFG':10,'GCFB':18,
                      'CGBF':18,'GBFC':8,'BGCF':8}
    assert Counter(failed.values()) == {1:20,2:36,3:16}
    print('Path: 222 input, four parity exceptions, 72 exclusions, 150 left.')
    print('Path exclusions by order:',sorted(counts.items()))
    return failed


if __name__ == '__main__':
    rows = Path(sys.argv[1]).read_text().splitlines()
    check(w for p,w in map(str.split, rows) if p==PROFILE)
