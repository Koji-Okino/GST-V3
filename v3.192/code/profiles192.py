"""Check six star profiles, the exact fibers, and a second interpolation."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path
here = Path(__file__).resolve().parent
run_path(str(here / 'limit.py'))


def profiles():
    raw = (here.parent / 'data' / 'boundary190.tsv').read_bytes()
    assert sha256(raw).hexdigest() == 'bbc0a011d95f094f367e882eebf5c6ca2202141d351694f59b1dd4f8ba35b470'
    header, *rows = raw.decode('ascii').splitlines()
    assert len(rows) == 51 and header.split() == ['n','A','E','profile','status','edges']
    labels = range(5)
    pairs = list(combinations(labels, 2))
    stars = {}
    for row, line in enumerate(rows, 1):
        n, A, E, code, status, edges = line.split()
        assert (n, A, E) == ('12', '4', '8')
        singleton = list(map(int, code[:5]))
        pair = dict(zip(pairs, map(int, code[5:]), strict=True))
        assert sum(singleton) == 4 and sum(pair.values()) == 22
        def weight(i,j):
            return pair[min(i,j),max(i,j)]
        # A split contributes to an edge exactly when its endpoints stay together.
        residual = {}
        for i,j in pairs:
            a = sum(singleton[u] for u in labels if u != i and u != j)
            b = sum(pair[s] for s in pairs if (i in s) == (j in s))
            residual[i,j] = 12 - a - b
        assert list(residual.values()) == list(map(int, edges.split(',')))
        assert sum(residual.values()) == 8 and min(residual.values()) >= 0
        for center in labels:
            rest = [u for u in labels if u != center]
            if any(residual[t] for t in combinations(rest, 2)):
                continue
            assert singleton[center] == 2 and sorted(singleton[u] for u in rest) == [0,0,1,1]
            assert all(singleton[u] + weight(u,center) == 3 for u in rest)
            i,h = [u for u in rest if singleton[u]]
            k,l = [u for u in rest if not singleton[u]]
            m0 = (weight(i,h), weight(k,l))
            m1 = (weight(i,k), weight(h,l))
            m2 = (weight(i,l), weight(h,k))
            assert all(sum(t) == 4 for t in (m0,m1,m2))
            assert sum(min(t) == 0 for t in (m0,m1,m2)) <= 1
            d = tuple(sorted((m1[0]+m2[0], m1[1]+m2[1])))
            assert d[0] != 4 or m1 == m2 == (2,2)
            assert row not in stars
            stars[row] = d
            print('Row', row, code, 'degrees', *d)
    assert stars == {3:(4,4),5:(3,5),8:(4,4),11:(3,5),13:(4,4),16:(4,4)}
    print('All 51 profiles checked. Six residual stars.')


def fibers():
    # Pairs of fractions represent real and imaginary parts. Test x = c y
    # exactly, with y = 0 at the two points above infinity.
    roots = [
        ((F(-19,82), F(-171,82)), (F(19,1601), F(-760,1601))),
        ((F(-19,82), F(171,82)), (F(19,1601), F(760,1601))),
        ((F(-19,7), 0), (F(19,56), 0)),
        ((F(-19,55), 0), (F(19,6), 0)),
        ((-1,0), (1,0)),
        ((F(-931,31),0), (0,0))]
    assert len({t for pair in roots for t in pair}) == 12
    for pair,c in zip(roots, [(0,1),(0,-1),(1,0),(-1,0),(0,0),None], strict=True):
        for a,b in pair:
            x = (361*(1-a*a+b*b), -722*a*b)
            y = (931*a+31*(a*a-b*b), 931*b+62*a*b)
            if c is None:
                assert y == (0,0) and x != (0,0)
            else:
                u,v = c
                assert y != (0,0) and x == (u*y[0]-v*y[1], u*y[1]+v*y[0])
    print('Twelve distinct inverse images verified over Q(i).')
    return roots


# Interpolate B_j (degree < 4) before applying the singleton multipliers.
# This check shares the sign equations with jet192.py, but does not
# interpolate the principal parts I_j or take their derivatives.
p = 65537
assert all(p % a for a in range(2,257))
ii = 256
assert (ii*ii+1) % p == 0

def inv(a):
    return pow(a,-1,p)

def reduce(t):
    return t.numerator * inv(t.denominator) % p

def phi(z):
    return 361*(1-z*z) % p, z*(931+31*z) % p

def polar(j,v,w):
    x,y = v
    a,b = w
    return (ii*(x*a+y*b),x*a-y*b,x*b+y*a)[j] % p

def K(j,z):
    return polar(j,phi(z),phi(z))

def evaluation(z):
    return (1,z,z*z % p)

def add(v,w):
    return tuple((a+b) % p for a,b in zip(v,w))

def scale(c,v):
    return tuple(c*a % p for a in v)

def interpolate(j,points):
    assert len(set(points)) == 4 and all(K(j,z) == 0 for z in points)
    v = (-361,31)
    lead = polar(j,v,v)
    maps = []
    for z in points:
        others = [a for a in points if a != z]
        poly = lambda u: (u-others[0])*(u-others[1])*(u-others[2]) % p
        unit = scale(inv(poly(z)),evaluation(z))
        maps.append((scale(inv(lead),unit),scale(poly(2)*inv(K(j,2)),unit),
                     scale(poly(3)*inv(K(j,3)),unit)))
    result = []
    for sig in product([1,-1],repeat=4):
        block = []
        for column in zip(*maps):
            base = (0,0,0)
            for s,r in zip(sig,column):
                base = add(base,scale(s,r))
            block.append(base)
        # A complete first fiber and a complete second fiber with different
        # signs occupy the same pair, since the directions interchange.
        whole = sig[0] == sig[1] and sig[2] == sig[3]
        result.append((whole and sig[0] == sig[2],whole and sig[0] != sig[2],block))
    return result

def data(label,z):
    x,y = phi(z)
    L = [(x,y),(-y,x),(y,x),(x,-y)][label]
    U = (-inv(L[1]),0)
    signs = []
    corrections = []
    for j in range(3):
        s = polar(j,L,L) * inv(K(j,z)) % p
        assert s in (1,p-1)
        signs.append(s)
        corrections.append(scale(-polar(j,L,U)*inv(K(j,z)),evaluation(z)))
    return signs,corrections

def rank_three(rows):
    # Fraction-free elimination with three columns.
    basis = {}
    for row in rows:
        for k in range(3):
            if row[k] == 0:
                continue
            if k not in basis:
                basis[k] = row
                break
            old = basis[k]
            row = tuple((old[k]*x-row[k]*y) % p for x,y in zip(row,old))
    return len(basis) == 3

def check(roots):
    sets = [[(reduce(a)+ii*reduce(b)) % p for a,b in pair] for pair in roots]
    assert len(set(sum(sets,[]))) == 12
    bases = [interpolate(j,sets[2*j]+sets[2*j+1]) for j in range(3)]
    checked = skipped = 0
    for i,h in permutations(range(4),2):
        e,A = data(i,2)
        f,B = data(h,3)
        # Normalize each derivative vector by its own label signs.
        # For the value condition use the two equal products e_j f_j.
        (k,l), = [(u,v) for u,v in combinations(range(3),2) if e[u]*f[u]%p == e[v]*f[v]%p]
        tables = []
        for j in range(3):
            table = []
            for ns,empty,(D,G2,G3) in bases[j]:
                da = scale(-e[j],add(add(G2,A[j]),D))
                db = scale(f[j],add(add(G3,B[j]),scale(-1,D)))
                table.append((ns,empty,scale(e[j],D),da,db))
            tables.append(table)
        for group in product(*tables):
            ns,empty,value,da,db = zip(*group)
            if sum(ns) >= 2 or sum(empty) >= 2:
                skipped += 1
                continue
            rows = [add(value[k],scale(-1,value[l]))]
            for v in (da,db):
                rows.extend(add(v[j],scale(-1,v[2])) for j in (0,1))
            assert rank_three(rows)
            checked += 1
    assert (checked,skipped) == (44928,4224)
    print('Remainder interpolation modulo',p,'rank three',checked,'skipped',skipped)

if __name__ == '__main__':
    profiles()
    check(fibers())
