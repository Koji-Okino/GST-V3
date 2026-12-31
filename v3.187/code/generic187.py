"""Weight-15 rank checks with one or two distinct node weights."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from math import prod
from itertools import combinations_with_replacement
from flint import fmpz_mpoly_ctx, fmpz_mat, fmpq_mat, fmpz_poly


def matrix(mode):
    if mode == 'mixed':
        K = fmpz_mpoly_ctx.get(('w','u','v','t','r'))
        w,u,v,t,r = K.gens()
        h = [2,-t*u-r*v]
        for i in range(2,8):
            h.append(h[1]*h[-1]-w*h[-2])
        y = [h[i]+t*u**i+r*v**i for i in range(8)]
        params = ('t','r')
        sample = (2,19)
    else:
        K = fmpz_mpoly_ctx.get(('p','q','s','z','t'))
        p,q,s,z,t = K.gens()
        d = [1,t*z,p,q,s]
        h = [4]
        for i in range(1,8):
            h.append(-sum(d[j]*h[i-j] for j in range(1,min(4,i-1)+1))
                     -(i*d[i] if i <= 4 else 0))
        y = [h[i]+t*z**i for i in range(8)]
        params = ('t',)
        sample = (19,)
    B = fmpz_mpoly_ctx.get(params)
    parts = [v for n in range(1,8)
             for v in combinations_with_replacement(range(2,8),n) if sum(v) == 15]
    assert len(parts) == 26
    entries = {}
    for j,v in enumerate(parts):
        for mon,coeff in prod(y[i] for i in v).to_dict().items():
            key = mon[:-len(params)]
            row = entries.setdefault(key,[{} for _ in parts])
            row[j][mon[-len(params):]] = coeff

    # Fix one minor using independent specialized rows in descending lex order.
    rows, points = [], []
    for key in sorted(entries,reverse=True):
        row = [B.from_dict(d) for d in entries[key]]
        point = [f(*sample) for f in row]
        if fmpz_mat(points+[point]).rank() > len(points):
            rows.append(row)
            points.append(point)
            if len(points) == 26:
                return rows,B
    raise ArithmeticError('No minor found')


def grid(n,d):
    return fmpz_mat([[i**j for j in range(d)] for i in range(-(n//2),n-n//2)])


def solve(A,Y):
    X,den = fmpq_mat(A).solve(fmpq_mat(Y)).numer_denom()
    assert den == 1 and A*X == Y
    return X


def determinant(rows,B,mixed):
    # Separate row degree sums bound the determinant degree in each parameter.
    m = 1+sum(max(f.degrees()[0] for f in row) for row in rows)
    n = 1+sum(max(f.degrees()[1] for f in row) for row in rows) if mixed else 1
    size = len(rows)
    col = [f for row in rows for f in row]
    d = 1+max(max(f.degrees()) for f in col)
    # Pad the pure case with an unused second variable.
    coef = fmpz_mat(size**2*d,d)
    for h,f in enumerate(col):
        for power,c in f.to_dict().items():
            i,j = power if mixed else (power[0],0)
            coef[d*h+i,j] = c
    values = []
    first = grid(m,d)
    for p in grid(n,d).tolist():
        v = (coef*fmpz_mat(d,1,p)).entries()
        w = first*fmpz_mat(size**2,d,v).transpose()
        values.append([fmpz_mat(size,size,row).det() for row in w.tolist()])
    Y = solve(grid(n,n),fmpz_mat(values))
    X = solve(grid(m,m),Y.transpose())
    print('Mixed' if mixed else 'Pure','interpolation grid',m,n)
    if mixed:
        return B.from_dict({(i,j):c for i,row in enumerate(X.tolist())
                            for j,c in enumerate(row) if c})
    return fmpz_poly(X.entries())


def pure():
    D = determinant(*matrix('pure'),False)
    roots = sorted(int(u) for u,n in D.roots())
    assert D and roots == list(range(-4,4))
    print('Pure degree',D.degree(),'integer roots',*roots)


def mixed():
    rows,B = matrix('mixed')
    D = determinant(rows,B,True)
    t,r = B.gens()
    factors = ((t+1)*(t+2)*(t+r-2)**2*(t+r)**3*(t+r-1)**4
               *(r-1)**9*(t-1)**10*(t-r)**10*r**26*t**33)
    F = D//factors
    assert F*factors == D
    assert F.degrees() == (22,16) and F.total_degree() == 27
    F = F//F.content()
    # Rename the second variable M, and eliminate t.
    M = r
    R = F.compose(t,M-2-t).resultant(F.compose(M-2-t,t),'t')
    assert R.degrees() == (0,498)
    data = R.to_dict()
    polynomial = fmpz_poly([data.get((0,i),0) for i in range(499)])
    roots = sorted(int(z) for z,mult in polynomial.roots())
    assert roots == list(range(-2,7))
    print('Mixed residual degrees',*F.degrees(),'total',F.total_degree())
    print('Resultant degree',polynomial.degree(),'integer roots',*roots)


if __name__ == '__main__':
    pure()
    mixed()
