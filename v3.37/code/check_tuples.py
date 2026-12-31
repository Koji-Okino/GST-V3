"""Test prescribed input paths, including changed records with sign zero."""
import csv
import itertools
import json
import spectrum as S

def check():
    signs={}
    with (S.ROOT/'results/signs.csv').open() as f:
        for r in csv.DictReader(f):signs[int(r['profile']),r['signs']]=int(r['feasible'])
    assert len(signs)==351
    decisions=histories=0
    for ep in S.ENDS:
        for sig in map(''.join,itertools.product('+-0',repeat=3)):
            fixed={r:(0,0) for r in S.RECS}
            fixed[2]=fixed[12]=(1,0)
            for r,z in zip(S.SPECIAL,sig):
                choices=S.catalog(r)[1]
                fixed[r]=choices[z,max(w for k,w in choices if k==z)]
            fixed=S.translate(fixed,ep)
            last=len(S.local(3,ep[0])[0])-1
            fixed[3]=(last,last)
            assert S.inspect_pairs(fixed,ep)[0]==sig
            for i,t in enumerate(S.PROFILES):
                for retained in S.m.UNIVERSAL:
                    result=S.solve(t,retained,ep,pairs=fixed)
                    assert result['feasible']==bool(signs[i,sig])
                    if result['feasible']:
                        obj=result['history']
                        assert all(tuple(obj['intervals'][str(r)][2:])==fixed[r] for r in S.RECS)
                        assert result['support']==S.ACTIVE
                        histories+=1
                    decisions+=1
    assert (decisions,histories)==(56160,13760)
    example={int(r):tuple(ids) for r,ids in json.loads((S.ROOT/'examples/paths.json').read_text()).items()}
    assert example[7]==(0,45) and example[17]==(0,69)
    assert S.inspect_pairs(example,S.ENDS[0])==('+0+',18,22)
    reverse={r:pair[::-1] for r,pair in example.items()}
    for t in S.PROFILES:
        a,b=[S.solve(t,pairs=x)['feasible'] for x in (example,reverse)]
        assert (a,b)==(t[4]==3 or t[3]==t[4],t[3]==3 or t[3]==t[4])
    print('PASS',decisions,'fixed-tuple decisions,',histories,'preserved positive tuples, example and reversal on 13 profiles')
if __name__=='__main__':check()
