"""Recreate (9)-(12) directly. No import from either certificate verifier."""
from rebuild import ROOT
from itertools import combinations
from collections import Counter
import json
if not __debug__: raise RuntimeError('Enable assertions')
proof=next(t for t in map(json.loads,(ROOT/'data/vieta.jsonl').read_text().splitlines()) if t[0]==987)
_,p,w,targets,pole,terms=proof
assert (p,w,targets,pole)==('111001112212222','AbNhLcKgLNf',[987,988],6)
assert 'A'+w[:0:-1].swapcase()=='AFnlGkClHnB'
labels='ABCDEFGHIJKLMNO'
subsets=list(combinations(range(5),1))+list(combinations(range(5),2))
degrees=dict(zip(labels,map(int,p)))
order=[7,8,9,10,0,1,2,3,4,5]
turn=[6]+order+[6]
assert [w[i].upper() for i in turn]==list('KGLNFABNHLCK')
expected=[
 ('ABCFGJO',1,None),('ABFILM',-1,None),('ACGHLM',1,(6,9)),('CFMNO',-1,(4,6)),
 ('BGIMO',1,(4,5)),('BCHJLN',-1,None),('BHIMN',-1,(8,10))]
assert terms[:6]==[[2,7],[2,10],[4,0],[4,1],[3,2],[4,3]]
assert len(terms)==13
coefs=Counter()
for k,((weight,(a,s)),exp) in enumerate(zip(terms[6:],expected),1):
    assert sum(a)==0 and s*weight==[2,-1,1,-1,-1,-2,2][k-1]
    vals={l:sum(a[j] for j in group) for l,group in zip(labels,subsets)}
    invisible=''.join(c for c in labels if degrees[c] and not vals[c])
    lead=vals['K']
    degree=9-sum(degrees[c] for c in invisible)
    assert (invisible,lead)==exp[:2]
    for j in range(5):
        coefs['s'+str(j)]+=s*weight*a[j]*lead
    for c in invisible:
        for i in order:
            if w[i].upper()==c: coefs[i]-=s*weight
        if degrees[c]>w.upper().count(c): coefs[c]-=s*weight
    # Recover signs from the number of forced roots to the right in the chart.
    marks=[]
    for j,i in enumerate(turn):
        h=w[i] if j<=4 else w[i].swapcase()
        val=vals[h.upper()]
        if not val: continue
        neg=sum(w[d].upper() in invisible for d in turn[j+1:])%2
        marks.append((i,(val<0)^h.islower()^bool(neg)))
    arcs=[(i,j) for (i,u),(j,v) in zip(marks,marks[1:]) if u!=v]
    assert len(arcs)==degree and arcs==([] if exp[2] is None else [exp[2]])
    print(k,tuple(a),invisible,lead,arcs)
    for i,j in arcs:
        x=j if s==1 else i
        assert x!=6
        coefs[x]-=s*weight
assert all(not value for key,value in coefs.items() if type(key) is str)
assert sum(coefs.values())==0
gaps=[sum(coefs[i] for i in order[k:]) for k in range(1,len(order))]
assert gaps==[2,0,0,2,4,4,3,4,0]
print('Coefficients of successive positive gaps in E:',*gaps)
print('The intervals give E < 0 and the gaps give E > 0.')
