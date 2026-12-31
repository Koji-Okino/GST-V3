"""Replay the finite reduction of the 3,824 signed orders from GST v3.89.

The profile exclusions proved algebraically in the paper are applied first.
The program checks the discrete inputs to those arguments. It then tests the
clean matching factors and the last three-singleton sign alternatives.
"""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
import resource
import sys

sys.dont_write_bytecode = True
from branches import SPLITS, EDGES, cases, observed, reason

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data"
OUTPUT = ROOT / "results"
HASHES = {
    "candidates.txt": "4cca18ed2f2c42d61ad87d5fb9d6a9e7fa2df3cc9b26a68bdde651a49a7e495e",
    "survivors.txt": "10d45b17d124178aec88f99f3c77ed22ac676a7ba0900c1ec63a9fa1beb9ca07",
}
NORMAL2 = "110001222222022"
NORMAL4 = ("111100122122122", "111100221221122")
THREE = "111002211222220"
ANALYTIC = {NORMAL2: 558, NORMAL4[0]: 132, NORMAL4[1]: 16,
            "111100112112223": 20, "111100121121223": 4, "110002222223011": 8}
SIGNS = {"F": (-1, 1, 1), "G": (1, -1, 1), "J": (1, 1, -1)}


def read(name):
    raw = (INPUT / name).read_bytes()
    assert sha256(raw).hexdigest() == HASHES[name], name
    return [line.split() for line in raw.decode("ascii").splitlines()]


def edge(i, j):
    return "".join(sorted((i, j)))


def factors(e):
    return [s for s in SPLITS if len(set(e) & set(s)) != 1]


def profile(p, q):
    assert len(p) == 15 and p.isdigit() and sum(map(int, p)) == 19
    d = p[:5].count("1")
    assert d in (2, 3, 4) and p[:5] == "1"*d+"0"*(5-d)
    assert max(map(int, p[5:])) <= 3 and p[5:].count("0") <= 1
    m = dict(zip(SPLITS, map(int, p)))
    for e in EDGES:
        if not m[e]:
            assert m[e[0]] == m[e[1]]
    deg = {e: 9-sum(m[s] for s in factors(e)) for e in EDGES}
    assert len(q) == 10 and list(deg.values()) == list(map(int, q))
    assert sum(deg.values()) == 14-2*d
    if p not in (NORMAL2, *NORMAL4):
        return
    # For each of the three normal profiles verify all forced products,
    # including singleton factors and their multiplicities.
    i, j, a, b, c = "34125" if p == NORMAL2 else "12345"
    cross = [edge(u, v) for u in (i, j) for v in (a, b, c)]
    assert not m[edge(i, j)] and all(not deg[e] for e in cross)
    assert [m[s] for s in (a, b, c, edge(b, c), edge(a, c), edge(a, b))] == [1,1,0,2,2,1]
    common = [s for s in cross+[i, j] if m[s]]
    assert sum(m[s] for s in common) == 12
    for z, extra in ((a, [b, edge(b,c)]), (b, [a, edge(a,c)]),
                     (c, [a, b, edge(a,b)])):
        actual = [s for k in (i, j) for s in factors(edge(k, z)) if m[s]]
        assert sorted(actual) == sorted(common+extra*2)
    assert deg[edge(i, j)] == 2
    # Read the internal degrees in the order r,s,5 of Section 2.
    internal = (edge(a,b),edge(a,c),edge(b,c))
    z = tuple(deg[e] for e in internal)
    expected = {NORMAL2:(4,2,2), NORMAL4[0]:(2,0,2), NORMAL4[1]:(4,0,0)}
    assert z == expected[p], (p, internal, z)
    sizes = [m[edge(i,k)]+m[edge(j,k)] for k in (a,b,c)]
    r,s,t = sizes
    # Compute the degrees of F0, X0, Y0 from both halves of (9).
    dims = (9-r-s,8-r-t,8-s-t)
    assert dims == tuple(k-u for k,u in zip((5,2,2),z))
    if p == NORMAL4[0]:
        assert internal == ('34','35','45') and sizes == [2,4,4]
        assert dims == (3,2,0)
    print(p, "internal edges", internal, "q", z, "degrees of F0,X0,Y0", dims)


def decode(p, w):
    assert 0 < len(w) <= 19 and len(w) % 2 == 1 and w[0] == "A"
    assert all("A" <= c.upper() <= "O" for c in w)
    seq = [SPLITS[ord(c.upper())-65] for c in w]
    counts = Counter(seq)
    for a, n in zip(SPLITS, map(int, p)):
        assert counts[a] <= n and (n-counts[a]) % 2 == 0
    return seq


def triple(p, w, seq):
    values = {}
    for quartet, h, I, J, K, eps, m in cases(p):
        assert quartet not in values
        values[quartet] = eps*prod(observed(w, seq, e) for e in I+J)
    assert sorted(values) == ["1245", "1345", "2345"]
    return tuple(values[q] for q in sorted(values))


def main(generate):
    records = read("candidates.txt")
    rows = read("survivors.txt")
    assert len(records) == len({p for p,q,n in records}) == 25
    assert len(rows) == len(set(map(tuple,rows))) == 3824
    assert Counter(p for p,w in rows) == {p:int(n) for p,q,n in records}
    assert [p for p,q,n in records] == sorted(p for p,q,n in records)
    for p, q, n in records:
        profile(p, q)
    print("Both input digests, 25 residual vectors and three sets of split products verified.")
    hk = Counter()
    retained, excluded, last = [], [], []
    by_proof, by_branch, by_letter = Counter(), Counter(), Counter()
    for p, w in rows:
        seq = decode(p, w)
        if p in ANALYTIC:
            if p in NORMAL4:
                assert "N" not in w.upper() and "O" not in w.upper()
            if p == NORMAL4[0]:
                # Split 3 is C, 4 is D, 14 is H and 24 is K.
                left, right = sorted((seq.index('3'), seq.index('4')))
                inside = sum(e in ('14','24') for e in seq[left+1:right])
                total = sum(e in ('14','24') for e in seq)
                assert inside % 2 == (total-inside) % 2 == 0
                hk[inside, total] += 1
            by_proof[p] += 1
            excluded.append(f"{p} {w} profile")
            continue
        why = reason(p, w)
        if why:
            quartet, h, test = why
            by_branch[p,quartet,h,test] += 1
            excluded.append(f"{p} {w} {test} {quartet} {h}")
            if p == THREE:
                assert triple(p,w,seq) == (-1,-1,-1)
            continue
        if p == THREE:
            letters = "".join(c for c in "FGJ" if c in w.upper())
            assert letters in SIGNS and w.upper().count(letters) == 2
            assert triple(p,w,seq) == SIGNS[letters]
            by_letter[letters] += 1
            if letters != "J":
                excluded.append(f"{p} {w} singleton-{letters}")
                continue
            last.append((p,w))
            excluded.append(f"{p} {w} quartic")
            continue
        retained.append((p,w))
    assert hk == {(0,0):88, (0,2):32, (2,2):12}
    print("132 orders: H,K counts (between C,D / total)", sorted(hk.items()))
    assert by_proof == ANALYTIC
    assert by_branch == {("110002122223012","1345",3,"hidden"):12,
                         (THREE,"1245",3,"hidden"):4,
                         (THREE,"1345",3,"hidden"):4,
                         ("111001122212212","2345",4,"variation"):16}
    assert by_letter == {"F":4, "G":4, "J":112}
    print("All 3,824 words passed the split parity and multiplicity checks.")
    print("Profile proofs removed 738 words. Both d=4 normal profiles omit N and O.")
    print("Clean matchings removed 20 words by hidden degrees and 16 by sign variation.")
    print("Signs in order 1245, 1345, 2345: F -++ (4), G +-+ (4), J ++- (112).")
    counts = Counter(p for p,w in retained)
    assert len(counts) == 17 and len(retained) == 2930 and len(excluded) == 894
    assert [sum(n for p,n in counts.items() if p[:5].count("1")==d)
            for d in (2,3,4)] == [2116,758,56]
    assert [p for p in counts if "0" in p[5:]] == []
    assert len(last) == 112
    gone = {tuple(row.split()[:2]) for row in excluded}
    stay = set(retained)
    assert len(gone)==894 and len(stay)==2930 and not (gone & stay)
    assert gone | stay == set(map(tuple,rows))
    missing = [(p,w) for p,w in gone if '0' in p[5:]]
    assert len({p for p,w in missing})==8 and len(missing)==878
    assert len(gone)-len(missing)==16
    print("Disjoint partition verified. Missing pair: 8 profiles / 878 orders. All pairs: 16 additional exclusions.")
    files = {
        "candidates.txt": [f"{p} {q} {counts[p]}" for p,q,n in records if counts[p]],
        "survivors.txt": [f"{p} {w}" for p,w in retained],
        "exclusions.txt": excluded,
        "last112.txt": [f"{p} {w}" for p,w in last],
    }
    if generate:
        OUTPUT.mkdir(exist_ok=True)
    for name, lines in files.items():
        raw = ("\n".join(lines)+"\n").encode("ascii")
        target = OUTPUT / name
        if generate:
            target.write_bytes(raw)
        assert target.read_bytes() == raw, name
    print("Quartic argument removes the final 112 missing-pair orders.\n17 profiles, 2,930 orders (2,116 + 758 + 56), 894 exclusions.")
    print("All four result files agree byte for byte.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--generate", action="store_true", help="write the four result files")
    main(parser.parse_args().generate)
