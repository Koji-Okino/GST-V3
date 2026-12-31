"""Verify the v3.96 input, both exact checks and the seven v3.97 tables."""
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
    "candidates.txt": "e738594bc51e534b8f006cc5471c89949214d5a1aaa17f9f4dd9c1c1a75916ce",
    "survivors.txt": "da2e59646acca95f5ed14be9256c6a53007d49753515d029de60051cd80889d1",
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
    assert len(rows)==len(set(rows))==96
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
    assert sorted(i for m in groups.values() for i in m)==list(range(1,97))
    assert Counter(map(len,groups.values()))=={4:22,2:4}
    print("v3.96 digests and residual degrees verified. Both orbit checks give 96 orders in 26 classes.")
    return groups


def example(record):
    """Check the complete coefficient row of the worked resultant equation."""
    i,p,w,_,V,E,T,C = record
    assert i==3 and w=="AGkbHnnHM"
    chart = residual.Chart(p,w,V)
    assert V[3]==[0,1,-1,0,0] and V[15]==[1,1,-2,1,-1]
    assert chart.invis[3]==set("AHIJO") and chart.roots[3]==[]
    equation = ["h",3,"F",234]
    assert equation in E
    eq = chart.equation(equation[:-1])
    assert {key:a for key,a in eq.items() if a} == {
        ("scalar",3):2, ("b","F"):-1,
        ("hidden","F",0):1, ("hidden","F",4):1, ("hidden","F",7):1,
        ("res","F","I"):1, ("res","F","J"):1, ("res","F","O"):1}
    print("Row 3 verified. The evaluation of y-z at both roots of F has multiplier 234.")


def certificates(rows,groups):
    records = list(map(json.loads,(DATA/"residual.jsonl").read_text(encoding="ascii").splitlines()))
    assert [r[0] for r in records]==[3,16]
    covered, first = residual.verify(rows,records)
    check, stats = second.verify(rows,records)
    assert covered==check and first==[s[:-1] for s in stats]
    assert [sum(c) for c in list(zip(*stats))[2:]]==[33,38,144,71,48,356,8,337,27,25,23646]
    assert all(marks+roots>0 and unmarked>0 and quads+derivs==strict+weak and strict>0
               for _,_,_,_,marks,roots,unmarked,quads,derivs,strict,weak,_,_ in stats)
    assigned = {}
    for record in records:
        i,p,w,members = record[:4]
        assert members==groups[i] and assigned.keys().isdisjoint(members)
        assigned.update(dict.fromkeys(members,i))
    assert sorted(assigned)==covered and len(assigned)==8
    print("Two exact certificates agree. 144 mark, 71 residual and 48 unmarked-quadratic equations.")
    print("356 quadruple terms and 8 derivative terms. 337 strict, 27 weak, 25 comparisons, 23646 ordered assignments.")
    example(records[0])
    columns = "row word contrasts roots marks residuals unmarked quadruples derivatives strict weak comparisons configurations"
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
        # the two charts that can meet the reflection test in Section 7.
        for t in (1,2):
            assert (("I" in neg[t])==("L" in neg[t]))==(order in ("AGKB","BGKA"))
        assert all((ch in neg[1])==(ch in neg[2]) for ch in "IL")
        before[order] += 1
        if methods[i]=="open":
            after[order] += 1
        result.append(tsv(i,w,chart,order,*neg,methods[i]))
    assert before==dict(AGKB=66,BAGK=12,GKBA=12,ABGK=2,BGKA=2,GKAB=2)
    assert after==dict(AGKB=58,BAGK=12,GKBA=12,ABGK=2,BGKA=2,GKAB=2)
    print("F, H, J, N and O have positive sign at A, G, K and B in all 96 input orders.")
    print("Reflection passes the endpoint sign test only for AGKB and BGKA.")
    print("Open chart counts: AGKB 58, BAGK 12, GKBA 12, ABGK 2, BGKA 2, GKAB 2.")
    return result


def compute():
    rows = table("survivors.txt")
    groups = classes(rows)
    assigned,checks = certificates(rows,groups)
    methods = {i:("residual" if i in assigned else "open") for i in range(1,len(rows)+1)}
    orbits = [tsv("representative","profile","word","size","rows","method")]
    for k,members in groups.items():
        assert all(methods[i]==methods[k] and assigned.get(i,k)==k for i in members)
        orbits.append(tsv(k,*rows[k-1],len(members),",".join(map(str,members)),methods[k]))
    assert Counter(len(m) for k,m in groups.items() if k not in assigned)=={4:20,2:4}
    assert Counter(len(m) for k,m in groups.items() if k in assigned)=={4:2}
    excluded = [tsv("row","profile","word","method","representative")]
    opened = []
    for i,row in enumerate(rows,1):
        if i in assigned:
            excluded.append(tsv(i,*row,methods[i],assigned[i]))
        else:
            opened.append(row)
    assert (len(excluded)-1,len(opened))==(8,88)
    assert sorted(opened+[rows[i-1] for i in assigned])==sorted(rows)
    flow = [tsv("profile","residual","input","excluded","left"),
            tsv(PROFILE,"2202022000",len(rows),len(assigned),len(opened))]
    tables = {"candidates.txt":[f"{PROFILE} 2202022000 {len(opened)}"],
              "survivors.txt":[" ".join(r) for r in opened],
              "flow.tsv":flow, "excluded.tsv":excluded, "orbits.tsv":orbits,
              "certcheck.tsv":checks, "endpoints.tsv":endpoints(rows,methods)}
    print("Disjoint partition verified. 8 exclusions in 2 classes and 88 open orders in 24 classes.")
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
