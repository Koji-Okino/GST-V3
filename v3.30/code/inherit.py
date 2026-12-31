"""Recompute the six-row spectrum used by the two-system test."""
from graphs import *
import csv,sys

KEYS=(626,689,725,736,745,756)
RADICES=tuple(len(var[k]) for k in KEYS)
WORDS=list(product(*(range(r) for r in RADICES)))


def check():
    assert RADICES==(4,4,2,2,2,4)
    with (ROOT/'data/v329_candidates.csv').open() as f:
        P=[tuple(map(int,row[:8])) for row in list(csv.reader(f))[1:]]
    assert len(P)==2547
    scores=[bytearray(len(P)) for _ in WORDS]
    for v in (530,497,489,479,443):
        T=paths(571,v);H=max(map(len,T))-1;h=H-1
        forced=[];optional=defaultdict(list)
        for (x,y),(_,_,_,row,digit) in graph(v).items():
            if min(len(T[x]),len(T[y]))<h+1:continue
            hit=int(len(T[y])==h+1)
            targets=[(2*x,2*y+hit),(2*x+1,2*y+1)]
            if row<0:forced.extend(targets)
            else:optional[row,digit].extend(targets)
        assert {row for row,digit in optional}==set(KEYS)-({626} if v==530 else set())
        queries=defaultdict(list)
        for col,(endpoint,p,q,level,rho,t,i,j) in enumerate(P):
            if endpoint==v:
                assert level==h and len(T[p])==len(T[q])==H+1
                if (v,p,q) in UNIVERSAL:assert case(v,p,q)['t']==t
                queries[q].append((col,2*p+1,t))
        for digits,output in zip(WORDS,scores,strict=True):
            G=[[] for _ in range(2*len(T))]
            for x,y in forced:G[x].append(y)
            for row,digit in zip(KEYS,digits,strict=True):
                for x,y in optional[row,digit]:G[x].append(y)
            for q,items in queries.items():
                dist=[-1]*len(G);dist[2*q]=0;queue=[2*q]
                for x in queue:
                    for y in G[x]:
                        if dist[y]<0:dist[y]=dist[x]+1;queue.append(y)
                for col,state,t in items:
                    assert dist[state]>=0
                    output[col]=41+t-dist[state]
    expected=(ROOT/'data/v329_scores.bin').read_bytes()
    assert b''.join(scores)==expected
    maxima=[max(s) for s in scores]
    sets=[{j for j,x in enumerate(s) if x==maximum} for s,maximum in zip(scores,maxima)]
    intersection=set.intersection(*sets)
    names=[r[:3] for r in P]
    assert {names[j] for j in intersection}==set(UNIVERSAL)
    probe=WORDS.index(tuple(PROBE.get(k,0) for k in KEYS))
    assert probe==WORDS.index((1,0,1,0,0,2))
    assert maxima[0]==41 and maxima[probe]==43
    assert len(sets[0])==252 and len(sets[probe])==60
    assert sets[0]&sets[probe]==intersection and len(intersection)==20
    assert min(map(len,sets))==60
    result=dict(settings=512,scores=512*2547,probe_word='101002',zero_maximum=41,
                probe_maximum=43,zero_pairs=252,probe_pairs=60,intersection_pairs=20,
                minimum_pair_set=60,score_sha256=sha(expected))
    print('PASS 1304064 inherited scores recomputed byte for byte')
    print('PASS two-system intersection: 252 and 60 give exactly 20 pairs; every system has at least 60')
    return result


if __name__=='__main__':
    result=check()
    if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
