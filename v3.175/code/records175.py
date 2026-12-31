"""Check the new five-record incidences over the rationals."""
from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from fractions import Fraction
from collections import Counter
from csv import DictReader
from functools import cache
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

LABELS = tuple("12345") + tuple(map("".join, combinations("12345", 2)))
# Indicators modulo constants, using differences with the fifth coordinate.
V = {s: tuple(int(i in s) - int("5" in s) for i in "1234") for s in LABELS}


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**k * x * det([r[:k] + r[k+1:] for r in rows[1:]])
               for k, x in enumerate(rows[0]) if x)


@cache
def independent(*names):
    return any(det([tuple(V[s][i] for i in cols) for s in names])
               for cols in combinations(range(4), len(names)))


def minor(*s):
    return det([V[t] for t in s])


def choose(row):
    old=int(row["bound174"])
    w = dict(zip(LABELS, map(int, row["profile"]), strict=True))
    O = set(row["observed"].split(","))
    heavy = {s for s in LABELS if w[s] >= 2}
    assert len(O) == 5 and O <= heavy
    if len(heavy) != 7:
        assert old < 8
        return

    a, b = sorted(heavy - O)
    L = {s for s in LABELS if not independent(a, b, s)}
    if not (L.isdisjoint(O) and w[a] == w[b] == 2 and sum(w[s] for s in L) == 4
            and any(independent(*T) for T in combinations(sorted(O), 4))):
        assert old < 8
        return
    off = sorted(set(LABELS) - L)
    if max(sum(w[i] for i in off if not minor(a,b,s,i)) for s in off) < 4:
        assert old < 8
        return
    S = [s for s in off if w[s] == 1]
    assert sum(w.values()) == 18
    I = {s: sorted(i for i in O if not minor(a,b,s,i)) for s in S}
    one = [s for s in S if len(I[s]) == 1]

    pairs = [(s,t) for s,t in combinations(one, 2) if I[s] == I[t]]
    for s,t in pairs:
        if any(not independent(c,s,t) for c in (a,b)):
            return 4, "shared", a,b,s,t,I[s][0]
    if old != 8:
        return
    assert len(S)==4
    assert all(independent(c, s, I[s][0]) for c in (a,b) for s in one)
    if pairs:
        s,t = pairs[0]
        return 7, "distinct", a,b,s,t,I[s][0]

    for x in S:
        if len(I[x]) != 2:
            continue
        assert all(independent(c, x, i) for c in (a,b) for i in I[x])
        outside = sorted(O - set(I[x]))
        t = outside[0]
        def heights(i):
            d = minor(x,i,b,a)
            return Fraction(minor(x,t,i,a),d), Fraction(minor(x,t,b,i),d)
        for s in one:
            k = I[s][0]
            assert k in outside and minor(x,s,b,a)
            r,l = heights(s)
            u,v = [(h-r,g-l) for i in outside if i!=k for h,g in [heights(i)]]
            if det([u,v]) or any((h==0)!=(g==0) for h,g in (u,v)):
                return 7, "mixed", a,b,x,s,k

    for x in S:
        if len(I[x]) != 2:
            continue
        for s in S:
            if len(I[s]) >= 2:
                continue
            triples = sorted({tuple(sorted(j for j in O if not minor(c,s,i,j)))
                              for c in (a,b) for i in O if minor(c,s,i,x)
                              and sum(not minor(c,s,i,j) for j in O)==3})
            if len(triples)>=2:
                return 7, "two-triples", a,b,x,s,"/".join(",".join(t) for t in triples[:2])

    for T in combinations([s for s in S if not I[s]], 3):
        if independent(*T) or any(minor(a,b,T[0],s) for s in T[1:]):
            continue
        assert all(independent(c,i,j) for c in (a,b) for i,j in combinations(T,2))
        return 8, "collinear", a,b,*T
    return 8, "pending", a,b,"-","-","-"


def compute(file):
    with file.open(encoding="ascii",newline="") as f:
        rows = list(DictReader(f,delimiter="\t"))
    assert len(rows)==len({(r["profile"],r["observed"]) for r in rows})==5166
    cnt, tot = Counter(), Counter()
    out = ["profile\tobserved\tbound174\tbound175\tmethod"]
    witnesses = ["profile\tobserved\tmethod\ta\tb\tx\ts\tk"]
    for row in rows:
        n = m = int(row["bound174"])
        method = "-"
        p,o = row["profile"],row["observed"]
        ans = choose(row) if n > 4 else None
        if ans:
            m, method, *evidence = ans
            cnt[method] += 1
            witnesses.append("\t".join([p,o,method]+evidence))
        tot[m] += 1
        out.append("\t".join([p,o,str(n),str(m),method]))
    assert cnt=={'shared':187,'distinct':31,'mixed':21,'two-triples':3,'collinear':5,'pending':11}
    assert tot=={1:1135,2:404,4:2423,5:392,6:562,7:234,8:16}
    for k in sorted(cnt):
        print(k,cnt[k])
    print("Bounds",*sorted(tot))
    print("Counts",*(tot[i] for i in sorted(tot)))
    return {"five175":"\n".join(out)+"\n", "witnesses175":"\n".join(witnesses)+"\n"}


if __name__=="__main__":
    base=Path(__file__).resolve().parents[1]
    for key,content in compute(base/"data"/"five174.tsv").items():
        assert content.encode("ascii") == (base/"results"/(key+".tsv")).read_bytes()
