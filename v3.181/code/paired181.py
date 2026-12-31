"""Verify the paired rows and the rank criterion in the inherited ID table."""
from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from csv import DictReader
from sympy import Matrix, diag

ids = [1,5,6,7,8,9,11,12,*range(17,29),31,32,33,34]
independent = [5,6,7,8,11,12,19,21,22,23,24,25,31,33]
labels = '1 2 3 4 5 12 13 14 15 23 24 25 34 35 45'.split()
def v(s):
    return Matrix([int(k in s)-int('5' in s) for k in '1234'])

def check(rows):
    actual, free, full = [], [], 0
    raw_independent = []
    triple, aligned = [], []
    for row in rows:
        if row['case'] != 'paired':
            continue
        i = int(row['id'])
        actual.append(i)
        a,b,k = [row[x] for x in ['a','b','k']]
        s,t = row['simple'].split(',')
        observed = row['observed'].split(',')
        outer = [x for x in observed if x != k]
        # Integer determinant before choosing any of the four directions
        # as affine base. Subtract the indicator at label 1, instead of 5.
        original = Matrix([[int(x in d)-int('1' in d) for x in '2345'] for d in outer])
        if original.det(method='berkowitz'):
            raw_independent.append(i)
        weight = dict(zip(labels,map(int,row['profile'])))
        assert len(set(observed)) == 5 and k in observed
        assert weight[s] == weight[t] == 1 and s != t
        assert sorted([a,b]+observed) == sorted(x for x in weight if weight[x] == 2)
        assert row['bound'] == '7'
        basis = Matrix.hstack(*map(v,[k,outer[0],b,a]))
        N = basis.inv()
        x,y,r,w = N*v(s)
        assert not y and x*r*w
        N = diag(1,1,x/r,x/w)*N
        x,y,r,w = N*v(t)
        assert not y and x*r and r == w and r != x
        data=[]
        for name in outer:
            z,y,r,w = N*v(name)
            assert y
            data.append(Matrix([z/y,r/y,w/y]))
        rings = []
        for c in (1,(N*v(t))[2]/x):
            h = [[v[k]-c*v[0] for v in data] for k in (1,2)]
            rings.append(h)
        assert len(set(rings[0][0])) == 2
        if any(any(a.count(v) == 3 and len({t for u,t in zip(a,b) if u==v}) == 2 for v in a)
               for h in rings for a,b in (h,h[::-1])):
            triple.append(i)
        if any(len(set(a)) == len(set(b)) == 2 and
               a.count(a[0]) == 2 and all((v==a[0])==(w==b[0]) for v,w in zip(a,b))
               for a,b in rings):
            aligned.append(i)
        if Matrix.hstack(*[j-data[0] for j in data[1:]]).det():
            free.append(i)
        passed=0
        for base in data:
            triples=[(r*w,r*z,w*z) for z,r,w in [j-base for j in data]]
            if Matrix(triples).rank() == 3:
                passed+=1
        assert passed >= 3
        full+=passed
    assert actual == ids and free == independent and full == 91
    assert raw_independent == free
    print('independent IDs', ','.join(map(str,free)))
    print('triple',triple,'aligned',aligned)
    assert triple == [5,6,7,8,11,12,31,33] and aligned == [1,9,32]
    print('paired 24, rank-three bases 91/96, independent outer directions 14')
if __name__ == '__main__':
    with (Path(__file__).resolve().parents[1]/'results'/'seven180.tsv').open() as f:
        check(DictReader(f,delimiter='\t'))
