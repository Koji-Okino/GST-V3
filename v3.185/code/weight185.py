"""Rebuild (14) from the full second-order operator (12) over Q.

For weight w and length l use the basis X**(w-l) p_lambda, so the
evaluation at p_i=X is X**w. Its restriction to one weight is constant.
Test ranks with all rows and then with only the weight-n unknowns.
The numerical input list and the target ranks come from moments185.log.
No moment values or recurrence code are imported.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from flint import fmpz_mat


@cache
def partitions(n, largest):
    if not n:
        return ((),)
    return tuple((k,)+rest for k in range(min(n,largest),0,-1)
                 for rest in partitions(n-k, k))


@cache
def operator(lam):
    # Four coefficients per target: constant, XY, X^2, X*z.
    # Differentiation counts ordered pairs, even for repeated parts.
    terms = {}
    def add(parts, pos, value):
        key = tuple(sorted(parts, reverse=True))
        terms.setdefault(key,[0,0,0,0])[pos] += value
    for i, a in enumerate(lam):
        rest = lam[:i]+lam[i+1:]
        if a == 1:
            add(rest,1,1)
        else:
            add(rest+(a-1,),1,a)
            add(rest+(a-1,),2,a)
            add(rest+(a-1,),3,-a*(a-1))
            for h in range(1,a-1):
                add(rest+(h,a-1-h),2,a)
        for j, b in enumerate(rest):
            add(rest[:j]+rest[j+1:]+(a+b-1,),0,-a*b)
    return tuple((key,*values) for key,values in terms.items())


def check(e,m,q,k,target):
    N, s, r = e*m, e+m, e*m-e-m-q
    f = {():1}
    for w in range(1,2*k+1):
        for lam in partitions(w,w):
            value = sum(f[key]*(a+b*r+c*N+d*s)
                        for key,a,b,c,d in operator(lam))
            f[lam], remainder = divmod(value,w)
            assert not remainder

    for n, (size,rank,extra) in zip((k-1,k), (target[:3],target[3:]), strict=True):
        labels = [p for j in range(n+1) for p in partitions(j,j)]
        assert len(labels) == size
        rows = [[f[tuple(sorted(p+v,reverse=True))] for v in labels] for p in labels]
        assert fmpz_mat(rows).rank() == rank
        # A homogeneous polynomial of weight n has one coefficient per
        # partition of n. Its evaluation is X^n times their sum.
        width = len(partitions(n,n))
        part = [row[-width:] for row in rows]
        inc = fmpz_mat(part+[[1]*width]).rank()-fmpz_mat(part).rank()
        assert inc == extra == int(n == k)
        yield int(size > rank)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"results"/"moments185.log"
    cases = Counter()
    singular = Counter()
    for line in path.read_text().splitlines():
        if not line or not line[0].isdigit():
            continue
        e,m,q,d,A,B,k,r,*target = map(int,line.split())
        assert r==e*m-e-m-q
        before, after = check(e,m,q,k,target)
        cases[d>1] += 1
        singular[d>1] += before
    assert (cases[False],cases[True]) == (222,137)
    assert (singular[False],singular[True]) == (58,22)
    print("Full operator (12), exact ranks:",cases[False],cases[True])
    print("Singular before minimum:",singular[False],singular[True])
    print("Evaluation increments restricted to weight n: 0 then 1 for all",sum(cases.values()))
