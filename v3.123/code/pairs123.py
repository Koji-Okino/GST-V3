"""Bilinear tests at the two double poles and exact final inventory."""
from collections import Counter
from four120 import check_bilinear
from census123 import run as census
from crosscheck121 import get
from real123 import reflection

def run():
    first=census()
    pool=set(map(tuple,get('two108')))
    left={(i,w,d) for i,w,d in first if (w,d) in pool}
    assert len(left)==len(pool)==108
    records=get('pairs123')
    assert len(records)==25
    for i,w,d,weights in records:
        left.remove((i,w,d))
        check_bilinear(w,d,*d,weights)
    vals=[abs(v) for i,w,d,weights in records for j,v in weights]
    print('Bilinear identities',len(records),'nonzero entries',len(vals),'maximum',max(vals))
    assert sorted(left)==list(map(tuple,get('remaining123'))) and len(left)==83
    print('Rows',sorted(Counter(i for i,w,d in left).items()))
    print('Double letters',sorted(Counter(d for i,w,d in left).items()))
    row2={(w,d) for i,w,d in left if i==2}
    assert {reflection(w,d) for w,d in row2}==row2
    print('Reflection-stable orders in row 2:',sorted(a for a in row2 if reflection(*a)==a))
    print('Remaining orders:',len(left))

if __name__=='__main__':run()
