"""Exact subset-sum criterion when every background record uses matching paths."""
from model import *

LENGTHS=tuple(CAP.values());RECORDS=tuple(CAP);FULL=(1<<len(LENGTHS))-1
SUMS=tuple(sum(LENGTHS[i] for i in range(len(LENGTHS)) if mask>>i&1) for mask in range(FULL+1))

@cache
def submasks(mask):
    answer={0:0};sub=mask
    while sub:
        answer.setdefault(SUMS[sub],sub);sub=(sub-1)&mask
    return answer

BYTOTAL={a:tuple(m for m in range(FULL+1) if SUMS[m]==a) for a in range(42)}


def find(t):
    a,b,c,e,f=t
    for A in BYTOTAL[a]:
        B=FULL^A
        sa=next((s for s in submasks(A) if c<=s<=a-f),None)
        sb=next((s for s in submasks(B) if b<=s<=41-a-e),None)
        if sa is not None and sb is not None:return A,submasks(A)[sa],submasks(B)[sb]
    return None


def build(t,witness=None,v=497,p=2,q=139):
    witness=find(t) if witness is None else witness
    assert witness is not None
    A,AC,BC=witness;B=FULL^A;af=A^AC;be=B^BC
    a,b,c,e,f=t;data=case(v,p,q);marks={}
    assert AC&A==AC and BC&B==BC and SUMS[A]==a
    pools=[(AC,c,'A',1),(af,f,'A',2),(BC,b,'B',1),(be,e,'B',2)]
    for mask,target,region,color in pools:
        P=palette(data['H'],data['J'],region)
        for i,rec in enumerate(RECORDS):
            if not(mask>>i&1):continue
            word,_,_=event_poset(*CANON[rec]);take=min(len(word),target);target-=take
            for j,event in enumerate(word):marks[rec,event]=P[0 if j<len(word)-take else color]
        assert target==0
    verify_marks(marks,t,v,p,q)
    obj=actual_history(marks,v,p,q)
    assert all(x[2:]==[0,0] for k,x in obj['intervals'].items() if k!='6')
    return obj
