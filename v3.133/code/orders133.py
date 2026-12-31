"""Link inherited orders, certified exclusions, reflection and the printed lists."""
import limit
from bilinear133 import blocks, quadratic
import json,re
from collections import Counter
from pathlib import Path
from itertools import permutations
root=Path(__file__).resolve().parents[1]
folder=root/'data'
def read(name):return json.loads((folder/name).read_text('ascii'))
def image(p):
    dic={m:c for c,m in blocks.items()}
    change=str.maketrans('12345',p)
    return {c:dic[''.join(sorted(m.translate(change)))] for c,m in blocks.items()}
def reflect(w):
    table=image('21435')
    p=w.upper().index('B')
    a=w[:p+1][::-1]+w[p+1:][::-1].swapcase()
    if a[0].islower():a=a.swapcase()
    return ''.join(table[c.upper()] if c.isupper() else table[c.upper()].lower() for c in a)
def main():
    records=(folder/'orbits119.tsv').read_text('ascii').splitlines()[1:]
    seeds={int(r):w for r,_,w,n,h in map(lambda line:line.split(),records)}
    assert len(seeds)==14 and all('F' not in w.upper() for w in seeds.values())
    assert sorted(int(j) for t in records for j in t.split()[-1].split(','))==list(range(1,49))
    group=[]
    for p in permutations('12345'):
        try:a=image(''.join(p))
        except KeyError:continue
        if all((c in quadratic)==(a[c] in quadratic) for c in a):
            assert a['F']=='F'
            group.append(''.join(p))
    assert group==['12345','21435']
    print('Odd words',len(seeds),'cover 48 indices. Symmetries',group,'fix F.')
    active={tuple(v) for v in read('orders132.json')}
    assert len(active)==73
    for r,w,d in active:
        assert [x for x in quadratic if w.upper().count(x)==1]==[d]
        assert ''.join(c for c in w if c.upper()!=d)==seeds[r]
    drop=read('bilinear133.json')
    for r,w,d,p,q,cert in drop:active.remove((r,w,d))
    assert len(drop)==21 and len(active)==52
    assert sorted(active)==list(map(tuple,read('orders133.json')))
    pairs=set()
    for r,w,d in sorted(active):
        assert d!='F' and 'F' not in w.upper()
        if reflect(seeds[r])!=seeds[r]:continue
        u=reflect(w)
        assert u!=w and reflect(u)==w and (r,u,image('21435')[d]) in active
        pairs.add(tuple(sorted((w,u))))
    assert len(pairs)==6
    for x,y in sorted(pairs):print('Mirror pair',x,y)
    for k,expected in [(6,[0,1,3,1,3,2,2]),(8,[0,2,4,3,9,8,10]),(10,[0,0,0,0,2,2,0])]:
        dist=Counter(d for r,w,d in active if len(w)==k)
        assert [dist[q] for q in quadratic]==expected
        print('Real marks',k,'FHIJLNO',expected,'total',sum(expected))
    assert all(not any(c in w.upper() for c in 'FHJ') for _,w,d in active if len(w)==10)
    print('Remaining 52 signed orders, at most 46 classes.')
    for fname in ('paper.tex','PROOF_ja.md'):
        text=(root/fname).read_text('utf-8')
        signed=re.findall(r'\\mathtt\{([a-zA-Z]{6,10})\}',text)
        assert signed==[v[1] for v in drop]+[w for r,w,d in sorted(active)]
        for r,w,d,p,q,cert in drop:
            assert f'{r}&\\mathtt{{{w}}}&{d}&{p}&{q}&{len(cert)}' in text
    print('21 certificate rows and 52 survivors agree with both texts.')
if __name__=='__main__':main()
