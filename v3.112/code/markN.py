"""Exact column conditions for the word 012222212. Indices start at zero."""


def verify(s, V):
    if s["word"] != "012222212" or len(V) != 89:
        raise ValueError("wrong word or column count")
    adj = s["adj"]
    if len(adj) != len(V):
        raise ValueError("wrong graph size")

    def need(ok, detail):
        if not ok:
            raise ValueError(("markN", detail))

    def nn(S):
        return {k for i in S for k in range(len(V)) if (adj[i] >> k) & 1}

    def val(i, r):
        return sum(int(t) * v for t, v in zip(V[i], r))

    def u(i, y):
        return val(i, s["u"]("G1", y))

    U = {33, 34, 45, 46, 50, 51}
    D = {54, 55, 57, 58}
    C = set(range(35, 45)) | {47, 48, 49}
    pool = U | D | {13}
    need({i for i in range(len(V)) if u(i, "L")} == U | D | C, "GL")
    need(nn(U) == pool, "U")
    need(nn(D) - U == D | {13}, "D")
    need(nn(C) == C | {14, 15, 16, 17, 19}, "C")

    for i in sorted(pool | nn(C)):
        X = {y: val(i, r) for y, r in s["x"].items()}
        a, b, f, h, k, j, d, n, o, q, z, p, r, w, v = (
            X[y] for y in "ABFHIJLNOQZPSWV"
        )
        la = val(i, s["la"])
        g = lambda y: u(i, y)
        need(a == 0, i)
        if i in pool:
            need(b == k == n == 0 and f == h and d == o, i)
            need(j == la == p == f+d+w and r == j+d and z == f-d, i)
            need((j > f) == (i in U) and (j >= f) and g("S") == 0, i)
            need((g("N") > 0) == (i != 13), i)
            need(i in U or (f == q == 0) == (i in {55, 58}), i)
            need((g("B") > 0) == (i in D), i)
            need((g("J") > 0) == (g("F") > 0) == (g("Z") > 0), i)
            need((g("J") > 0 and g("H") == 0) == (i == 57), i)
            if not g("H"):
                need(q-f == int(i == 57), i)
            if i in D:
                need(all(g(y) for y in "BFIJLNZ") and d == w == 0, i)
                if f == q == 0:
                    need(g("B")-g("F") == g("N")-g("I"), i)
        else:
            e = g("L")
            need((e > 0) == (i in C), i)
            need(all(g(y) == e for y in "FHIJLZS"), i)
            need(all(g(y) == 0 for y in "BNOW") and p == 0, i)
            need(j+d == o == k+r == f+e, i)
            need(h+k == b+f == d+z and h+n == j+o-e, i)
            need(la+k+d == j+o and k+v+f == b+h+d, i)
            need(d+o+w == b+n+e, i)
    return True
