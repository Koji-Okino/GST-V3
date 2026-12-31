"""Verify the v3.95 input, both exact checks and the seven v3.96 tables."""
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
    "candidates.txt": "dd3b9063e0696665d1af4aff7ac0d18826ec718e2f3013a65d54c728ad981018",
    "survivors.txt": "14dfde3b0e566aaf92bc2aae885641b31cf681f579f8eecb0c19a99057aa201e",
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
    assert len(rows)==len(set(rows))==114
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
    assert sorted(i for m in groups.values() for i in m)==list(range(1,115))
    assert Counter(map(len,groups.values()))=={4:26,2:5}
    print("v3.95 digests and residual degrees verified. Both orbit checks give 114 orders in 31 classes.")
    return groups


def example(record):
    """Pin the worked example to actual entries of the first certificate."""
    i,p,w,_,V,E,T,C = record
    assert i==4 and w=="AGkbiiM"
    chart = residual.Chart(p,w,V)
    comparison = [8,14,[1,4,9],[1,1,-1]]
    equation = ["r",[0,13,14],[1,1,-1],1,20,-14]
    inequality = [0,1,8,14,0,1,44]
    assert comparison in C and equation in E and inequality in T
    assert chart.roots[1]==[] and chart.roots[4]==[7,8] and chart.roots[9]==[13,14]
    assert chart.arcs[8]==chart.arcs[14]==(3,4)
    assert chart.roots[0]==[] and chart.roots[13]==[20,21] and chart.roots[14]==[22]
    assert chart.arcs[20]==(5,0) and chart.arcs[22]==(6,0)
    assert set.intersection(*(chart.invis[j] for j in (0,13,14)))==set("FJ")
    chart.compare(*comparison)
    eq = chart.equation(equation[:-1])
    assert {key:a for key,a in eq.items() if a} == {
        ("scalar",0):1, ("scalar",14):-1,
        ("hidden","O",20):1, ("hidden","N",20):-1,
        ("d",0,20):1, ("d",1,20):1, ("d",3,20):1,
        ("d",4,20):-1, ("d",5,20):-1, ("d",20,22):-1,
    }
    form,strict = chart.inequality(inequality[:-1])
    assert strict and {key:a for key,a in form.items() if a} == {
        ("d",0,8):1, ("d",1,14):1, ("d",0,14):-1, ("d",1,8):-1}
    print("Row 4 verified. r8 < r14 in (3,4), r20 on [0,13,14] after removing FJ with weight -14,")
    print("and the strict cyclic term [0,1,8,14,0,1,44] all occur in the certificate.")


def certificates(rows,groups):
    records = list(map(json.loads,(DATA/"residual.jsonl").read_text(encoding="ascii").splitlines()))
    assert [r[0] for r in records]==[4,6,17,21,28]
    covered, first = residual.verify(rows,records)
    check, stats = second.verify(rows,records)
    assert covered==check and first==[s[:-1] for s in stats]
    assert [sum(c) for c in list(zip(*stats))[2:]]==[78,77,323,95,590,21,562,49,17,23127]
    assert all(marks+roots>0 and quads+derivs==strict+weak and strict>0
               for _,_,_,_,marks,roots,quads,derivs,strict,weak,_,_ in stats)
    assigned = {}
    for record in records:
        i,p,w,members = record[:4]
        assert members==groups[i] and assigned.keys().isdisjoint(members)
        assigned.update(dict.fromkeys(members,i))
    assert sorted(assigned)==covered and len(assigned)==18
    print("Five exact certificates agree. 323 mark equations, 95 residual equations, 17 strict comparisons.")
    print("590 quadruple terms and 21 derivative terms. 562 strict, 49 weak, 23127 ordered assignments.")
    example(records[0])
    columns = "row word contrasts roots marks residuals quadruples derivatives strict weak comparisons configurations"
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
        before[order] += 1
        if methods[i]=="open":
            after[order] += 1
        result.append(tsv(i,w,chart,order,*neg,methods[i]))
    assert before==dict(AGKB=80,BAGK=14,GKBA=14,ABGK=2,BGKA=2,GKAB=2)
    assert after==dict(AGKB=66,BAGK=12,GKBA=12,ABGK=2,BGKA=2,GKAB=2)
    print("F, H, J, N and O have positive sign at A, G, K and B in all 114 input orders.")
    print("Open chart counts: AGKB 66, BAGK 12, GKBA 12, ABGK 2, BGKA 2, GKAB 2.")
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
    assert Counter(len(m) for k,m in groups.items() if k not in assigned)=={4:22,2:4}
    assert Counter(len(m) for k,m in groups.items() if k in assigned)=={4:4,2:1}
    excluded = [tsv("row","profile","word","method","representative")]
    opened = []
    for i,row in enumerate(rows,1):
        if i in assigned:
            excluded.append(tsv(i,*row,methods[i],assigned[i]))
        else:
            opened.append(row)
    assert (len(excluded)-1,len(opened))==(18,96)
    assert sorted(opened+[rows[i-1] for i in assigned])==sorted(rows)
    flow = [tsv("profile","residual","input","excluded","left"),
            tsv(PROFILE,"2202022000",len(rows),len(assigned),len(opened))]
    tables = {"candidates.txt":[f"{PROFILE} 2202022000 {len(opened)}"],
              "survivors.txt":[" ".join(r) for r in opened],
              "flow.tsv":flow, "excluded.tsv":excluded, "orbits.tsv":orbits,
              "certcheck.tsv":checks, "endpoints.tsv":endpoints(rows,methods)}
    print("Disjoint partition verified. 18 exclusions in 5 classes and 96 open orders in 26 classes.")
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
