"""Direct minor tests over F_1009 for the Laurent maps of v3.177 (47).

Each full-column-rank submatrix proves injectivity in characteristic zero.
The theorem for all indices uses the proof in the paper.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from itertools import product
from math import factorial, gcd, isqrt

P = 1009
assert all(P % k for k in range(2, isqrt(P)+1))


@cache
def parts(n, first, last):
    """All partitions in nondecreasing order with parts from first to last."""
    if not n:
        return ((),)
    return tuple((x,) + tail for x in range(first, min(last,n)+1)
                 for tail in parts(n-x, x, last))


def check(e, m, j):
    a = min(e//2+1, (m-1)//2)
    # Each source monomial determines its generator index i=j-weight.
    cols = [s for i in range(1,e) for s in parts(j-i,2,e)]
    low = Counter(tuple(l for l in s if l < a) for s in cols)
    index = {s:i for i,s in enumerate(sorted(cols, key=lambda s:
             (-sum(l < a for l in s), s)))}
    assert len(cols)==len(index)
    limit = (m+j)//2
    assert max(limit,e)<P
    theta = m*pow(e,-1,P)%P
    falling = [1]
    for k in range(limit):
        falling.append(falling[-1]*(theta-k)%P)
    invfac = [pow(factorial(k),-1,P) for k in range(limit+1)]
    pivots = {}
    for t in sorted(low, key=lambda s:(len(s),s)):
        stop = len(pivots)+low[t]
        for high in parts(m+j-sum(t),a,e):
            target = t+high
            # This selects a row of the full map. Include every column
            # dividing the target, even those with a different low part.
            row = {}
            factors = [tuple(((l,)*b, invfac[n-b]) for b in range(n+1))
                       for l,n in Counter(target).items()]
            for factors_s in product(*factors):
                s = sum((v for v,_ in factors_s), ())
                if s not in index:
                    continue
                value = falling[len(target)-len(s)]
                for _,inv in factors_s:
                    value = value*inv%P
                if value:
                    row[index[s]] = value
            while row:
                k = min(row)
                c = row[k]
                if k not in pivots:
                    inv = pow(c,-1,P)
                    pivots[k] = {l:v*inv%P for l,v in row.items()}
                    break
                for l,v in pivots[k].items():
                    z = (row.get(l,0)-c*v)%P
                    if z:
                        row[l] = z
                    else:
                        row.pop(l,None)
            if len(pivots)==stop:
                break
        assert len(pivots)==stop, (e,m,j,t,len(pivots),stop)
    assert len(pivots)==len(cols)
    return len(cols)


pairs = [(e,m) for e in range(8,21) for m in range(e+1,e+3*(e//2+1)-1)
         if m%e and gcd(e,m)>1]
assert len(pairs)==95
summary = Counter()
for e,m in pairs:
    # A relation for j < e could be multiplied by x_(e+1-j).
    summary[e,0] += 1
    for j in (e,e+1):
        r = check(e,m,j)
        assert not summary[e,j] or summary[e,j]==r
        summary[e,j] = r
print("Direct full-rank minors modulo",P)
print("e | pairs | rank at j=e | rank at j=e+1")
for e in range(8,21):
    if summary[e,0]:
        print(e,summary[e,0],summary[e,e],summary[e,e+1],sep=" | ")
print("Noncoprime pairs below the old threshold:",len(pairs))
print("Full-rank minors:",2*len(pairs))
