"""Exact additive certificates for conjugate-pair projections at double poles.

Letters stand for real coordinates at visible real marks and for twice
the real part at absent quadratics. Sums are taken in the indicated chart.
The order indices refer to the 38-entry table of v3.124.
"""
import limit
from collections import Counter
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BLOCKS = dict(zip('ABFGHIJKLMNO','1 2 12 13 14 15 23 24 25 34 35 45'.split()))
QUAD = 'FHIJLNO'
ROWS = []
for v in product(range(-2,3),repeat=5):
    if sum(v) or gcd(*v)!=1 or v < tuple(-i for i in v):
        continue
    b = {c:sum(v[int(k)-1] for k in block) for c,block in BLOCKS.items()}
    invisible = ''.join(c for c in BLOCKS if b[c]==0)
    degree = 9 - sum(1+(c in QUAD) for c in invisible)
    assert degree >= 0
    ROWS.append((b,invisible,degree))
assert len(ROWS)==165

# Each line gives a strict positive form, the signed weights on the
# common-sum differences, and the nonnegative weights on ordered gaps.
# Repeated letters in the two strings denote positive multiplicities.
PROOFS = {
 (0,'I'):('BMAGNK',[0,3,11,13,59,75,80],[
  ('FF','NNAB', [0,0,-1,1,-1,0], [0,0,0,0,0,0,1,0,0,1,1,0]),
  ('J','AM', [-1,0,-1,0,0,1], [0,0,0,1,1,0,1,0,0,0,0,0]),
  ('LL','BBNN', [0,0,1,1,-1,0], [0,2,1,0,0,0,0,1,0,1,1,0]),
  ('O','AB', [-1,1,-1,1,0,0], [0,0,0,0,0,1,1,0,0,1,0,0])]),
 (1,'I'):('AGNKBM',[0,3,11,13,59,75,80],[
  ('NNMG','FF', [0,0,1,-1,1,0], [0,0,0,1,0,0,0,1,1,0,0,1]),
  ('AM','J', [1,0,1,0,0,-1], [0,0,0,1,0,0,0,1,0,0,0,0]),
  ('BG','L', [0,-1,0,-1,1,0], [0,0,0,0,0,1,0,0,1,0,0,1]),
  ('KKNM','OO', [2,0,1,-1,-1,0], [1,0,1,1,0,0,0,1,1,0,1,0]),
  ('MMMA','HH', [2,0,3,-1,-1,-2], [2,3,1,3,0,0,0,3,1,0,1,0])]),
 (22,'L'):('GKNBMA',[0,3,11,12,65,75,84],[
  ('BM','H', [-1,0,-1,0,0,1], [1,0,0,0,0,0,0,0,0,0,0,1])]),
 (30,'N'):('BMAOGK',[0,2,12,13,59],[
  ('HOO','IAB', [-1,0,0,1], [0,0,0,0,0,0,0,0,1]),
  ('AMI','OOH', [1,0,0,-1], [0,0,0,0,0,0,0,1,0])]),
 (30,'O'):('GKNBMA',[2,3,65,80,84],[
  ('JNN','LBM', [0,1,0,0], [0,0,0,0,0,0,1,0,0]),
  ('ABL','NNJ', [0,-1,0,0], [0,0,0,0,0,1,0,0,0])])
}

def difference(lhs,rhs):
    ans=Counter(lhs)
    ans.subtract(rhs)
    return ans

def check(i,pole,w,d,details=False):
    expected,ids,certs=PROOFS[i,pole]
    letters=w.upper()
    assert pole in d and len(letters)==len(set(letters))==7
    pos=letters.index(pole)
    order=letters[pos+1:]+letters[:pos]
    assert order==expected
    gaps=[(a,b) for a,b in zip(order,order[1:])]
    sums={}
    for k,(b,invisible,degree) in enumerate(ROWS):
        if not b[pole] or degree>1:
            continue
        # Every absent letter stands for the sum over a conjugate pair.
        terms=Counter(invisible)
        terms.update(c for c in d if c in invisible)
        seen=[j for j,c in enumerate(letters) if b[c]]
        def sign(j):
            # Parity of invisible multiplicities before the slot.
            flips=sum(terms[c] for c in letters[:j])
            return b[letters[j]]*(-1)**(flips+w[j].islower())
        changes=[(letters[j],letters[l]) for j,l in zip(seen,seen[1:]+seen[:1])
                 if sign(j)*sign(l)*(-1)**(degree*(l<=j))<0]
        assert len(changes)==degree
        if degree:
            a,c=changes[0]
            name='r'+str(k)
            terms[name]=1
            if a!=pole:
                gaps.append((a,name))
            if c!=pole:
                gaps.append((name,c))
        sums[k]=terms
    assert list(sums)==ids
    equal=[difference(sums[k],sums[ids[0]]) for k in ids[1:]]
    strict=[difference([b],[a]) for a,b in gaps]
    for plus,minus,e,s in certs:
        assert len(e)==len(equal) and len(s)==len(strict)
        assert all(type(t)==int for t in e+s) and min(s)>=0 and max(s)>0
        acc=Counter()
        for t,row in zip(e+s,equal+strict):
            acc.update({c:v*t for c,v in row.items()})
        assert acc==difference(plus,minus)
    if details:
        return sums,gaps
    print('Index',i,'pole',pole,'order',order,'strict inequalities',len(certs))
    return len(certs)

def run():
    source=(ROOT/'data'/'remaining125.json').read_bytes()
    assert sha256(source).hexdigest()=='85b76733c066c619ff5dabe439e227f335905a84db7b2809e1bc73ccfbf63af3'
    words=dict(zip((0,1,19,22,26,29,30),json.loads(source),strict=True))
    assert sum(check(i,pole,*words[i][1:]) for i,pole in PROOFS)==14
    print('Verified 14 strict inequalities in five charts of four reflection classes.')

if __name__=='__main__':
    run()
