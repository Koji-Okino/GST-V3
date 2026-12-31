"""Exact replay. Rays are numbered from zero in lexicographic order."""
import limit
from collections import Counter
from pathlib import Path
import hashlib, json, sys
from contacts import system, dirs, dot, dotrow
from local import der_rows, eliminate, check2
from words import BASE, inputs, reflect, render


def heights(s, V, spec):
    key = s["key"]
    last = {y:j for j,(c,y) in enumerate(key)}
    H, Z = spec["H"], spec["Z"]
    assert H and all(y in s["ys"] and type(a)==int and a>0 for y,a in H)
    assert all((c,y) in key and type(a)==int for c,y,a in Z)
    raw = [sum(a*v[last[y]] for y,a in H) +
           sum(a*(v[key.index((c,y))]-v[last[y]]) for c,y,a in Z) for v in V.values()]
    positive = [i for i,t in enumerate(raw) if t>0]
    if not positive:
        assert "D" not in spec
        return raw
    print(s["word"],"positive columns before correction",[(i,raw[i]) for i in positive])
    masks = []
    scopes = sorted(set(tuple(C) for C,*_ in spec["D"]))
    rays = list(V.values())
    for C in scopes:
        assert tuple(sorted(set(C)))==C and min(C)>=0 and max(C)<len(V)
        masks.append(sum(1<<i for i in C))
        values = {i:raw[i] for i in C}
        count = 0
        for scope,c,y,H0,a in spec["D"]:
            if tuple(scope)!=C:
                continue
            assert c in s["marks"] and type(a)==int and a>0
            terms, vec = der_rows(s,c)
            j = [t[0] for t in terms].index(y)
            assert terms[j][2]==0 and j in H0
            assert len(H0)==len(set(H0)) and min(H0)>=0 and max(H0)<len(vec)
            others = [k for k in H0 if k!=j]
            rows = [vec[k] for k in others]
            assert eliminate(rows) == eliminate(rows+[vec[j]])
            for i in C:
                f = [dot(rays[i],dotrow(row)) for _,row,_ in terms]
                values[i] += a*(max([0]+[f[k] for k in others])-f[j])
            count += 1
        assert max(values.values())<=0
        print("Scope",C,"corrections",count,"adjusted",list(values.values()))
    adj = s["adj"]
    assert len(adj)==len(V) and all(a>>i&1 for i,a in enumerate(adj))
    def cover(forced, available):
        # Partition extensions according to use of the first available vertex.
        if any(not ((forced|available) & ~m) for m in masks):
            return
        assert available
        bit = available & -available
        available ^= bit
        cover(forced|bit, available & adj[bit.bit_length()-1])
        cover(forced, available)
    for i in positive:
        cover(1<<i, adj[i]^(1<<i))
    print("Every clique meeting a positive column is covered.")
    return raw


def digest(value):
    return hashlib.sha256(json.dumps(value,separators=(",",":")).encode("ascii")).hexdigest()


def run(output, compute):
    choices = inputs()
    spec = json.loads((BASE/"data/certificates.json").read_text("ascii"))
    summary = ["word\tcoordinates\tequations\tpeak\trays\tloops\tpairs\tA\tD\tS\tB\tlost\ttrace_sha256\trays_sha256\tgraph_sha256"]
    final = ["word\tindex\tunadjusted\tpositive_coordinates"]
    totals = Counter()
    for n, words in choices.items():
        reps = sorted(w for w in spec if sum(map(int,w))==n)
        assert all(w in words and w<=reflect(w) for w in reps)
        excluded = set(reps) | {reflect(w) for w in reps}
        remain = words-excluded
        if n==14:
            output["initial14.tsv"] = render(words)
        output["before_last.tsv" if n==13 else "remaining14.tsv"] = render(remain)
        if n==13:
            assert remain=={"111212221","111222112"}
        else:
            assert (len(words),len(remain),sum(w<=reflect(w) for w in remain))==(26,17,10)
            assert all("0" not in w[2:] and w[3]==w[5]=="2" for w in remain)
        for w in reps:
            s = system(w)
            V, peak, trace, a, ca, b, cb, adj = compute(w,s)
            s["adj"] = adj
            vals = heights(s,b,spec[w])
            count = ca+cb
            row = [w,s["n"],len(s["eq"]),peak,len(V),len(a),len(b),
                   *(count[k] for k in ["A","D","S","B","lost"]),
                   digest(trace),digest(list(V.values())),digest([list(b),adj])]
            summary.append("\t".join(map(str,row)))
            for j,v in enumerate(b.values()):
                marks = " ".join(c+"."+y+"="+str(q) for (c,y),q in zip(s["key"],v) if q)
                final.append("\t".join((w,str(j),str(vals[j]),marks)))
            totals[w] = len(b)
            print(w,len(V),len(a),len(b),spec[w]["H"],flush=True)
        print(n,"certificates",len(reps),"final columns",sum(totals[w] for w in reps),
              "excluded", len(excluded), "left", len(remain),"classes",sum(w<=reflect(w) for w in remain))
        for group in (words, excluded, remain):
            print(sorted(Counter((int(w[2]=="1"),w.count("2")) for w in group).items()))
    assert set(totals)==set(spec)
    output["stages.tsv"] = "\n".join(summary)+"\n"
    output["columns.tsv"] = "\n".join(final)+"\n"


def exact(w,s):
    V, peak, trace = dirs(s)
    a, ca = check2(s,V,False)
    b, cb = check2(s,a,True)
    return V, peak, trace, a, ca, b, cb, s["adj"]


if __name__=="__main__":
    out = {}
    run(out,exact)
    if len(sys.argv)>1:
        assert len(sys.argv)==2
        destination = Path(sys.argv[1])
        destination.mkdir()
        for name,value in out.items():
            (destination/name).write_bytes(value.encode("ascii"))
    for name,value in out.items():
        assert (BASE/"results"/name).read_bytes()==value.encode("ascii"),name
    print("Reproduced all",len(out),"tables.")
