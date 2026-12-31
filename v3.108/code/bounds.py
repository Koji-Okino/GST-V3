"""Extract the next inputs, count reflection classes and check degree substitutions."""
import limit
from collections import Counter
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
assert len(sys.argv)<=2
header,*rows=(ROOT/'results/eleven.tsv').read_text('ascii').splitlines()
assert len(rows)==237
keep=[row for row in rows if row.split('\t')[3] =='free']
known={row.split('\t')[1]:row.split('\t')[0] for row in keep}
assert len(keep)==138 and Counter(known.values())=={'0':100,'1':38}
def mirror(w):
    return ''.join(w[i] for i in (1,0,2,5,6,3,4,8,7))
assert all(known[mirror(w)]==e for w,e in known.items())
fixed=sum(w==mirror(w) for w in known)
orbits=len({min(w,mirror(w)) for w in known})
assert len(keep)+fixed==2*orbits and (fixed,orbits)==(2,70)
assert {w for w in known if w==mirror(w)}=={'111020222','111222200'}
excluded=(ROOT/'results/saturated16.tsv').read_text('ascii').splitlines()[1:]
blocked={line.split('\t')[1] for line in excluded}
assert len(blocked)==16 and not blocked.intersection(known)
assert blocked | set(known) == {s.split('\t')[1] for s in rows
                                if s.split('\t')[3] in ('open','free')}
print('Retained',len(keep),'fixed',fixed,'orbits',orbits)
out=('\n'.join([header]+keep)+'\n').encode('ascii')
if len(sys.argv)==2:
    Path(sys.argv[1]).write_bytes(out)
else:
    assert (ROOT/'results/remaining138.tsv').read_bytes()==out
# Number of centers, projective degree, generic length.
second=[(2,1,2)]
third=[(2,1,1),(2,1,6),(2,1,2),(2,1,2),(1,2,2),
       (2,1,4),(2,2,2),(2,3,2)]
def weight(entries):
    return sum(n*d*l for n,d,l in entries)
assert sum(n for n,d,l in second+third)==17
assert (weight(second),weight(third))==(4,54)
B=(((24*2**4*3-4)*3-4-68-weight(second))*3-12-4*3-weight(third))*3
assert B==30276-4*9-54*3==30078
assert B%2==0 and (7*B//2,3*B,9*B//2,10*B,3*B+1)==(105273,90234,135351,300780,90235)
print('New contributions',weight(second),weight(third),'degree bound',B)
print('Tangent',7*B//2,'special',3*B,'infinity',B,'conditional total',9*B//2)
print('Other double',10*B,'arc modulus exponent',3*B+1)
