"""Exclude the sextic factor of omega using the F139 coefficient table."""
import limit
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
from flint import nmod_poly, fmpz

P = 998244353
assert fmpz(P).is_prime()
L = nmod_poly([-8,28,-44,37,-13,-3,7],P)
X = nmod_poly([0,1],P)


def norm(rows):
    # Coefficient of u^i is row i, interpreted as a polynomial in s.
    coeff = [nmod_poly(row,P) % L for row in rows]
    columns = []
    for _ in range(6):
        columns.append([nmod_poly([int(h[j]) for h in coeff],P) for j in range(6)])
        coeff = [X*h % L for h in coeff]

    @lru_cache(None)
    def determinant(idx):
        if len(idx) == 1:
            return columns[-1][idx[0]]
        return sum((-1)**k * columns[6-len(idx)][i] * determinant(idx[:k]+idx[k+1:])
                   for k,i in enumerate(idx))
    return determinant(tuple(range(6)))


def main():
    data = (Path(__file__).resolve().parents[1]/'data'/'F139.json').read_bytes()
    assert sha256(data).hexdigest() == '1b17019c017c7e4a640ac3af0653867e949243ba864f24d885b9d576454bb41c'
    rows = json.loads(data)
    assert len(rows) == 323 and all(len(row)==327 for row in rows)
    a = norm(rows)
    b = norm([list(row) for row in zip(*rows,strict=True)])
    assert a.degree() == 6*322 and b.degree() == 6*326 and a.gcd(b) == 1
    print('Prime',P,'norm degrees',a.degree(),b.degree())
    print('Leading coefficients',int(a[1932]),int(b[1956]))
    print('Monic gcd 1.')


if __name__ == '__main__':
    main()
