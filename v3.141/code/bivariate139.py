"""Recover the coefficients [u^i v^j]F modulo 998244353 by exact interpolation.

Usage with a JSON path checks a supplied table. Add --write to create a fresh
table. Without a path the computation checks the distributed table.
"""
import limit
import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from operator import itemgetter
from pathlib import Path
from flint import nmod_mat, nmod_poly, fmpz
from endpoint137 import W, mons, tests

P = 998244353
assert fmpz(P).is_prime()
T = nmod_poly([0,1], P)
PHI = W(T)**4 * T**5 * (T*T+1) * (2*T-1)
COLS = mons(9)


def init():
    global polys
    polys = []
    for _, f in tests():
        degree = max(i+j for (_,_,_,_,i,j) in f.to_dict())
        polys.append((f, mons(9-degree)))
    assert len(polys) == 26 and sum(len(m) for f,m in polys) == 55


def slice_at(axis, k):
    """Fix u=k (axis 0) or v=k (axis 1) before evaluating the 55 rows."""
    entries = [T*0]
    slots = []
    for f, multipliers in polys:
        positions = {}
        for e,c in f.subs({'uv'[axis]: k}).terms():
            assert e[2+axis] == 0
            ij = tuple(e[4:])
            if ij not in positions:
                positions[ij] = len(entries)
                entries.append(nmod_poly([], P))
            entries[positions[ij]][e[3-axis]] = int(c % P)
        for a,b in multipliers:
            slots.extend(positions.get((i-a,j-b),0) for i,j in COLS)
    assert len(slots) == 55*55
    gather = itemgetter(*slots)
    degree = (382,380)[axis]
    f, g = T*0, T**0
    for x in range(500, 500+degree+2):
        values = gather([q(x) for q in entries])
        y = nmod_mat(55,55,values,P).det()
        delta = (y-f(x))/g(x)
        if x == 501+degree:
            assert not delta
        if delta:
            f = f + g*int(delta)
        g = g*(T-x)
    u,v = (T*0+k,T) if axis == 0 else (T,T*0+k)
    den = PHI*int(PHI(k))*(u-v)*((u*u-1)*v-u*u)*((v*v-1)*u-v*v)*(u*u-1)
    assert den and not f % den
    h = f // den
    bound = (326,322)[axis]
    assert h.degree() <= bound
    return [int(h[i]) for i in range(bound+1)]


def sample(k):
    return slice_at(0,k)


def powers(nodes, n):
    return nmod_mat([[pow(k,j,P) for j in range(n)] for k in nodes], P)


def table(jobs):
    ks = list(range(2,329))
    if jobs == 1:
        init()
        rows = list(map(sample, ks))
    else:
        with ProcessPoolExecutor(jobs, initializer=init) as pool:
            rows = list(pool.map(sample, ks))
        init()
    U = powers(ks[:323],323)
    result = U.solve(nmod_mat(rows[:323],P))
    assert powers(ks,323)*result == nmod_mat(rows,P)
    ts = [2,3,5,11]
    assert result*powers(ts,327).transpose() == nmod_mat([slice_at(1,k) for k in ts],P).transpose()
    return [list(map(int,row)) for row in result.tolist()]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('path', type=Path, nargs='?',
                        default=Path(__file__).resolve().parents[1]/'data'/'F139.json')
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--jobs', type=int, default=4, choices=(1,2,3,4))
    args = parser.parse_args()
    coeff = table(args.jobs)
    data = (json.dumps(coeff, separators=(',',':'))+'\n').encode('ascii')
    if args.write:
        with args.path.open('xb') as file:
            file.write(data)
    elif args.path:
        assert json.loads(args.path.read_bytes()) == coeff
    print('Prime', P, '323 by 327 coefficients. All 327 u-slices and four v-slices agree.')
    print('Coefficient SHA-256:',hashlib.sha256(data).hexdigest())


if __name__ == '__main__':
    main()
