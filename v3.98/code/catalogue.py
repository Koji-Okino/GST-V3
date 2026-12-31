"""Verify the v3.97 input, both exact checks and the seven v3.98 tables."""
import limit
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import residual
import second

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
HASH = {
    "candidates.txt": "e712636079cc6b3d16d73f509dea6ee6de5233cbfcdce0b26c9f53efa303504b",
    "survivors.txt": "f29f62b734698fd5da154c9ba9294768d1d3f159041cfc55a0cecdf1d317ebf0",
}
PROFILE = "110002122212122"
ABC = "ABCDEFGHIJKLMNO"


def table(name):
    raw = (DATA/name).read_bytes()
    assert sha256(raw).hexdigest() == HASH[name], name
    return [tuple(line.split()) for line in raw.decode("ascii").splitlines()]


def tsv(*fields):
    return "\t".join(map(str,fields))


def classes(rows):
    assert len(rows)==len(set(rows))==88
    degree = list(map(int,PROFILE))
    assert len(degree)==15 and sum(degree)==19
    splits = [(i,) for i in range(5)] + list(combinations(range(5),2))
    # The two labels agree precisely when both or neither lie in S.
    r = [9-sum(d for d,S in zip(degree,splits) if (a in S)==(b in S))
         for a,b in splits[5:]]
    assert "".join(map(str,r))=="2202022000"
    assert table("candidates.txt")==[(PROFILE,"2202022000",str(len(rows)))]
    lookup = {w:i for i,(_,w) in enumerate(rows,1)}
    groups = {}
    for i,(p,w) in enumerate(rows,1):
        assert p==PROFILE and w.startswith("A") and set(w.upper())<=set(ABC)
        assert all(d-w.upper().count(c) in (0,2) for c,d in zip(ABC,degree))
        words = residual.orbit(p,w)
        assert words==second.images(p,w)
        members = sorted(lookup[z] for z in words)
        assert i in members and groups.setdefault(members[0],members)==members
    assert sorted(i for m in groups.values() for i in m)==list(range(1,89))
    assert Counter(map(len,groups.values()))=={4:20,2:4}
    print("v3.97 digests and residual degrees verified. Both orbit checks give 88 orders in 24 classes.")
    return groups


def certificates(rows,groups):
    records = list(map(json.loads,(DATA/"residual.jsonl").read_text(encoding="ascii").splitlines()))
    assert [r[0] for r in records]==[11,11,14,14]
    # Positions refer to the original signed word and start at zero.
    assert [r[-1] for r in records]==[
        ["L",4,5,2,1,24635203], ["L",4,2,5,4,1188966],
        ["F",0,1,6,2,1063339464], ["F",0,6,1,2,181479168]]
    covered, first = residual.verify(rows,records)
    check, stats = second.verify(rows,records)
    assert covered==check and first==[s[:-1] for s in stats]
    assert [sum(c) for c in list(zip(*stats))[4:]]==[62,70,282,103,94,444,5,316,133,22,39842]
    assert all(marks+roots>0 and unmarked>0 and quads+derivs==strict+weak and strict>0
               for _,_,_,_,_,_,marks,roots,unmarked,quads,derivs,strict,weak,_,_ in stats)
    assigned = {}
    # Two complementary bounds exclude a single representative together.
    for left,right in zip(records[::2],records[1::2]):
        assert left[:4]==right[:4]
        i,p,w,members = left[:4]
        assert members==groups[i] and assigned.keys().isdisjoint(members)
        assigned.update(dict.fromkeys(members,i))
    assert sorted(assigned)==covered==[11,14,21,34,37,72,79,88]
    print("Both verifiers agree on four records. 282 mark, 103 residual and 94 unmarked-quadratic equations.")
    print("444 quadruple terms and 5 derivative terms. 316 strict, 133 weak, 4 additional hypotheses.")
    print("22 comparisons and 39842 ordered assignments. Each pair of bounds excludes one class.")
    columns = "row word bound multiplier contrasts roots marks residuals unmarked quadruples derivatives strict weak comparisons configurations"
    return assigned,[tsv(*columns.split())]+[tsv(*s) for s in stats]


def endpoints(rows,methods):
    result = [tsv("row","word","chart","order","negative_A","negative_G",
                  "negative_K","negative_B","method")]
    before,after = Counter(),Counter()
    for i,(_,w) in enumerate(rows,1):
        # Put M at infinity and orient the affine chart from G to K.
        left,right = w.upper().split("M")
        chart = right+left
        if chart.index("G")>chart.index("K"):
            chart = chart[::-1]
        order = "".join(c for c in chart if c in "AGKB")
        neg = []
        for mark in "AGKB":
            prefix = chart[:chart.index(mark)]
            suffix = chart[chart.index(mark)+1:]
            # Unmarked roots are conjugate or double. The sign at the
            # sample is therefore determined by the parity on either side.
            assert all(prefix.count(c)%2==suffix.count(c)%2 for c in "FHIJLNO")
            assert all(prefix.count(c)%2==0 for c in "FHJNO")
            neg.append("".join(c for c in "FHIJLNO" if prefix.count(c)%2) or "-")
        if order=="AGKB":
            assert neg==["-"]*4
        # I and L have the same sign at both endpoints precisely in
        # the two charts identified by the reflection sign test of v3.97.
        for t in (1,2):
            assert (("I" in neg[t])==("L" in neg[t]))==(order in ("AGKB","BGKA"))
        assert all((ch in neg[1])==(ch in neg[2]) for ch in "IL")
        before[order] += 1
        if methods[i]=="open":
            after[order] += 1
        result.append(tsv(i,w,chart,order,*neg,methods[i]))
    assert before==dict(AGKB=58,BAGK=12,GKBA=12,ABGK=2,BGKA=2,GKAB=2)
    assert after==dict(AGKB=54,BAGK=10,GKBA=10,ABGK=2,BGKA=2,GKAB=2)
    print("F, H, J, N and O have positive sign at A, G, K and B in all 88 input orders.")
    print("All seven quadratics are positive at A, G, K and B in all 58 input orders of type AGKB.")
    print("Open chart counts: AGKB 54, BAGK 10, GKBA 10, ABGK 2, BGKA 2, GKAB 2.")
    return result


def compute():
    rows = table("survivors.txt")
    groups = classes(rows)
    assigned,checks = certificates(rows,groups)
    methods = {i:("triangle" if i in assigned else "open") for i in range(1,len(rows)+1)}
    orbits = [tsv("representative","profile","word","size","rows","method")]
    for k,members in groups.items():
        assert all(methods[i]==methods[k] and assigned.get(i,k)==k for i in members)
        orbits.append(tsv(k,*rows[k-1],len(members),",".join(map(str,members)),methods[k]))
    assert Counter(len(m) for k,m in groups.items() if k not in assigned)=={4:18,2:4}
    assert Counter(len(m) for k,m in groups.items() if k in assigned)=={4:2}
    excluded = [tsv("row","profile","word","method","representative")]
    opened = []
    for i,row in enumerate(rows,1):
        if i in assigned:
            excluded.append(tsv(i,*row,methods[i],assigned[i]))
        else:
            opened.append(row)
    assert (len(excluded)-1,len(opened))==(8,80)
    assert sorted(opened+[rows[i-1] for i in assigned])==sorted(rows)
    flow = [tsv("profile","residual","input","excluded","left"),
            tsv(PROFILE,"2202022000",len(rows),len(assigned),len(opened))]
    tables = {"candidates.txt":[f"{PROFILE} 2202022000 {len(opened)}"],
              "survivors.txt":[" ".join(r) for r in opened],
              "flow.tsv":flow, "excluded.tsv":excluded, "orbits.tsv":orbits,
              "certcheck.tsv":checks, "endpoints.tsv":endpoints(rows,methods)}
    print("Disjoint partition verified. 8 exclusions in 2 classes and 80 open orders in 22 classes.")
    return {name:("\n".join(lines)+"\n").encode("ascii") for name,lines in tables.items()}


if __name__=="__main__":
    if len(sys.argv)==1:
        for name,raw in compute().items():
            assert (ROOT/"results"/name).read_bytes()==raw, name
        print("All seven tables match byte for byte.")
    elif len(sys.argv)==3 and sys.argv[1]=="--export":
        folder = Path(sys.argv[2])
        tables = compute()
        folder.mkdir()
        for name,raw in tables.items():
            (folder/name).write_bytes(raw)
        print("Seven new tables written.")
    else:
        raise SystemExit("Usage: python3 -B code/catalogue.py [--export NEW_FOLDER]")
