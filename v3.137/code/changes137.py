"""Increase exactly one coefficient at a time in the verified identities."""
from cubic137 import cubic, data
from quartic137 import basic,verify
from collections import Counter

def perturb(cols,weights):
    total=Counter()
    for f,a in zip(cols,weights,strict=True):
        total.update({m:n*a for m,n in f.items()})
    assert not any(total.values())
    for f,w in zip(cols,weights,strict=True):
        for m,n in f.items():
            total[m]+=(w+1)*n-w*n
        assert any(total[m] for m in f)
        total.subtract(f)
    assert not any(total.values())
    return len(cols)

if __name__=='__main__':
    n=0
    for row in data('cubic137'):
        _,forms=cubic(row)
        m=perturb([forms[j] for j,a in row[-1]],[a for j,a in row[-1]])
        n+=m
        print(row[1],m,'unit changes detected')
    q=data('quartic137')
    m=perturb(verify(basic()),[t[-1] for t in q['positive']+q['equations']])
    print(q['word'],m,'unit changes detected')
    assert n+m==4953
    print('Total',n+m)
