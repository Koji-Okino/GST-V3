"""Combine the degree and word tables without inferring existence."""
from profiles88 import generate
from pathlib import Path
from collections import Counter
import sys

def derive(orders):
    rows=generate()
    assert [p for p in rows if rows[p][1]=='orders']==list(orders)
    totals=[]
    candidates=[]
    for d in range(1,6):
        group=[p for p in rows if sum(map(int,p[:5]))==d]
        rejected=Counter(rows[p][1] for p in group)
        print('d',d,'| planes',len(group),'|',dict(sorted(rejected.items())))
        entries=[p for p in group if p in orders]
        if not entries:continue
        totals.append(tuple(sum(orders[p][i] for p in entries) for i in range(3)))
        survivors=[p for p in entries if orders[p][-1]]
        print('d',d,'| word totals',totals[-1],'| profiles with a word',len(survivors))
        if d==5:
            assert survivors==['111110112112222']
            assert rows[survivors[0]][0]=='0000000022'
            continue
        for p in survivors:
            assert p[:5]=='1'*d+'0'*(5-d)
            assert max(p[5:])<='3' and p[5:].count('0')<=2
            candidates.append((p,rows[p][0],orders[p][-1]))
    print('After the last algebraic exclusion:',len(candidates),'profiles,',sum(x[2] for x in candidates),'words')
    assert Counter(p[:5] for p,q,n in candidates)=={'11000':20,'11100':21,'11110':13}
    assert sum(x[2] for x in candidates)==725978
    support=Counter((sum(map(int,p[:5])),10-p[5:].count('0')) for p,q,n in candidates)
    assert [[support[d,h] for h in (8,9,10)] for d in (2,3,4)]==[[0,5,15],[0,5,16],[1,7,5]]
    assert [(p,q,n) for p,q,n in candidates if p[5:].count('0')==2]==[('111100021122223','0000020202',16)]
    assert all('0' in rows[p][0] for p in orders)
    print('Profiles by number of positive pair degrees | 8: 1, 9: 17, 10: 36')
    print('One profile with eight | 111100021122223 0000020202 16')
    return ''.join(f'{p} {q} {n}\n' for p,q,n in candidates)

if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]
    orders={p:tuple(map(int,t)) for p,*t in
            (x.split() for x in (root/'results/orders.txt').read_text().splitlines())}
    result=derive(orders)
    if sys.argv[1:]==['--list']: print(result,end='')
    else: assert result==(root/'results/candidates.txt').read_text()
