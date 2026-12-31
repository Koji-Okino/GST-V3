"""Symmetry classes of the signed words with a missing pair."""
from collections import Counter
from itertools import product
from pathlib import Path
import sys
from branches import SPLITS
if not __debug__:raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parents[1]
p='111002211222220'
q='2200400000'
def action(w,u,v,r):
    code='1'+('32' if u else '23')+('54' if v else '45')
    table=str.maketrans('12345',code)
    dest=[SPLITS.index(''.join(sorted(t.translate(table)))) for t in SPLITS]
    assert ''.join(p[i] for i in dest)==p
    assert ''.join(q[i-5] for i in dest[5:])==q
    if r:w=w[0]+w[:0:-1].swapcase()
    return ''.join(chr((65 if c.isupper() else 97)+dest[ord(c.upper())-65]) for c in w)
words={w for t,w in map(str.split,(root/'results/last112.txt').read_text().splitlines()) if t==p}
assert len(words)==112
classes=Counter()
for w in words:
    orbit={action(w,*a) for a in product([0,1],repeat=3)}
    assert orbit<=words and len(orbit)==8
    def cut(word):
        a=word.upper()
        i=a.index('I')
        return a[i+1:]+a[:i]
    def key(a):
        i,j=a.index('J'),a.rindex('J')
        return (a[i:j].count('M')!=1, a[:i].count('M')!=1,
                'N' in a, a.index('H')>=a.rfind('M'),a)
    classes[min(map(cut,orbit),key=key)] += 1
assert len(classes)==14 and set(classes.values())=={8}
for w in classes:
    i,j=w.index('J'),w.rindex('J')
    h=w.index('H')
    m0,m=w.index('M'),w.rindex('M')
    assert m0<w.index('B')<i<m<j and i<h<j and i<w.index('C')<j
    assert i<w.index('A')<j
    for z,other in [('K','L'),('L','K'),('N','M')]:
        if z not in w:continue
        a,b=w.index(z),w.rindex(z)
        assert w.count(z)==2 and not a<h<b and other not in w[a:b]
        assert b<j
    if m<h:
        assert i<w.index('A')<h and w.index('C')<h
        assert 'K' not in w or w.rindex('K')<h
    else:
        assert h<w.index('C')<j
raw=''.join(w+'\n' for w in sorted(classes)).encode('ascii')
out=root/'results/orbits.txt'
if sys.argv[1:]==['--generate']:out.write_bytes(raw)
assert raw==out.read_bytes()
print("Missing-pair profile: 14 orbits of 8 signed words, both label swaps and reversal verified.")
