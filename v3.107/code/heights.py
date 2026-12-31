"""Verify certificates with integer arithmetic only."""
import limit
import csv, json, sys
from collections import Counter
from itertools import combinations
from pencil_check import D, E, ORDER, LINES, ROOT, closure, independent
planes=sorted({closure(w) for t in combinations(E,3) if independent(w:=''.join(t))})
def degree(w):return sum(D[x] for x in w)
assert len(planes)==45 and max(map(degree,planes))==9
inc={w:[l for l in LINES if set(l)<=set(w)] for w in planes}
pairs=[(w,v,l) for w in planes for v in planes if w!=v
       if len(l:=''.join(sorted(set(w)&set(v))))>=2]
assert all(l in LINES for w,v,l in pairs)
inputs=[(int(r['epsilon']),r['motion_'+ORDER],r['full']) for r in
    csv.DictReader((ROOT/'results/final.tsv').read_text().splitlines(),delimiter='\t') if r['result']=='retained']
assert len(inputs)==len(set(x[1] for x in inputs))==141

def system(ep,word,full):
    m=dict.fromkeys(E,0)
    m.update(zip(ORDER,map(int,word)))
    assert all(independent(''.join(t)) for t in combinations(full,3))
    def mov(w):return sum(m[x] for x in w)
    def sta(w):return degree(w)-mov(w)-ep*('F' in w)
    def score(l):return degree(l)+mov(l)
    if max(map(score,LINES))==9:return [],{}
    names=[x for x in ORDER if m[x]]+planes
    units={x:[int(x==y) for y in names] for x in names}
    zero=[0]*len(names)
    rules={}
    def add(tag,A,B,b=0):
        assert tag not in rules
        rules[tag]=[a-c for a,c in zip(A,B)]+[int(b)]
    def splits(w):return [sum(units.get(x,zero)[i] for x in w) for i in range(len(names))]
    for x in ORDER:
        if m[x]:add('pos.'+x,units[x],zero,1)
    add('identity',splits('HNJO'),splits('IL'))
    for w in planes:
        l=max(inc[w],key=score)
        add('lower.'+w+'.'+l,units[w],splits(w),score(l)>degree(w))
        if degree(w)==9:add('upper.'+w,splits(w),units[w])
    for w,v,l in pairs:
        if sta(w)<degree(l)-ep*('F' in w):add('arrow.'+w+'.'+v,units[w],units[v])
    return names,rules

def main():
    cert=json.loads((ROOT/'data/heights.json').read_text())
    assert len(cert)==104
    out=['epsilon\tmotion_'+ORDER+'\tfull\tresult\twitness_size']
    cnt=Counter()
    for ep,word,full in inputs:
        names,rules=system(ep,word,full)
        size='-'
        if not rules:
            assert word not in cert
            state='pencil'
        else:
            d=cert.pop(word)
            size=str(len(d))
            assert d and all(type(x)==int and x>=0 for x in d.values())
            if set(d)==set(names):
                state='retained'
                for v in rules.values():
                    assert sum(d[x]*a for x,a in zip(names,v))>=v[-1]
            else:
                state='height'
                col=[sum(d[k]*rules[k][i] for k in d) for i in range(len(names)+1)]
                assert col[:-1]==[0]*len(names) and col[-1]>0
        cnt[ep,len(full),state]+=1
        out.append('\t'.join([str(ep),word,full,state,size]))
    assert not cert
    print(len(LINES),'lines',len(planes),'planes')
    for key in sorted(cnt): print(*key,cnt[key])
    mat=[[cnt[e,k,t] for t in ('pencil','height','retained')] for e in (0,1) for k in (3,4,5)]
    assert mat==[[11,0,9],[14,23,40],[0,4,0],[12,4,12],[0,4,8],[0,0,0]]
    targets=[r for r in out[1:] if 'retained' in r]
    assert len(targets)==69
    for p,rows in zip(sys.argv[1:],(out,[out[0]]+targets)):
        with open(p,'wb') as f:f.write(('\n'.join(rows)+'\n').encode('ascii'))
    print('All 104 integer certificates verified.')
if __name__=='__main__':main()
