"""Check the remaining strings against their split weights and recompute totals."""
import limit
from itertools import combinations
from collections import Counter
from pathlib import Path
import json

data = Path(__file__).resolve().parents[1] / 'data'
words = (data / 'profiles143.txt').read_text().splitlines()
blocks = [(j,) for j in range(1,6)] + list(combinations(range(1,6),2))
weights = {(w,c):int(x) for w in words for c,x in zip(blocks,w,strict=True) if int(x)}
assert len(set(words)) == len(words) == 964
assert Counter(weights.values()) == {1:5503,2:4462,3:975}
old = list(map(json.loads,(data / 'choices150.jsonl').read_text().splitlines()))
rows = [r for r in old if r['result']=='open']
assert len(old)==173 and len(rows)==7
keys = set()
for r in rows:
    w, J = r["profile"], tuple(r["center"])
    assert weights[w,J]==1 and len(J)==2
    keys.add((w,J))
    x,y,b = [j for j in range(1,6) if j not in J]
    i,j = J
    labels = Counter()
    for c in blocks:
        if c==J or (w,c) not in weights:
            continue
        v = {k:int(k in c) for k in range(1,6)}
        q = [v[x]-v[b],v[y]-v[b],v[i]-v[j]]
        sign = next(t for t in q if t)
        labels[tuple(sign*t for t in q),sign*(v[i]-v[b])] += weights[w,c]
    strings=[]
    for q,mu,n0,n1,pairs in r["marks"]:
        assert mu==1 and [n0,n1]==[labels[tuple(q),h] for h in [0,1]]
        assert pairs==([n1] if n0+n1==2 else [])
        strings.append('0'*n0+'1'*n1)
    assert len(strings)==10 and sum(map(len,strings))==17
    assert r['reflection']==(w=='111101221221111')
    print(w,*J,*strings)
    r["result"]='pair-ten'
assert [json.dumps(r,separators=(',',':')) for r in rows]==(data / 'choices151.jsonl').read_text().splitlines()
assert len(keys)==7 and Counter(sum((w,c) in keys for c in blocks) for w in words)=={0:958,1:5,2:1}
assert len(weights)-len(keys)==10933 and len(weights)==10940
print("Using the seven exclusions: 10940/10940 centers, 964/964 profiles. No open centers.")
