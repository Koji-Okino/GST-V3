"""Real order tests for the two remaining profiles."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name('limit.py')))

pairs = [''.join(a) for a in combinations('12345',2)]
profiles = ('111222422422332','111224422422330')

def multisets(i,case):
    weights = dict(zip(pairs,map(int,profiles[i][5:]),strict=True))
    a,b = ['34','35'] if i==0 else ['13','23']
    packets = [('D'+a,'D'+a,'D'+b,'D'+b)]
    if i==0:
        packets += [('D'+a,'D'+a,'X'+b), ('X'+a,'D'+b,'D'+b)]
    if case=='split':packets=[('D34','D34','X35')]
    for packet in packets:
        cap=weights.copy()
        for event in packet:
            cap[event[1:]]-=1
        double=[e for e in cap if cap[e]>=2] if case=='double' else [None]
        for c in double:
            base=Counter(packet)
            if c:base['C'+c]+=1
            for e in cap:
                base['B'+e]+=cap[e]-2*int(c==e)
            for four,five in product(['SS','W'] if c else ['SS','W','SR'],repeat=2):
                regular=(four+five).count('R')
                if regular>1:continue
                q=base+Counter(['S1','S2','S3']+[e+'4' for e in four]+[e+'5' for e in five])
                if not (c or regular):q['Z']=1
                keys=sorted(q)
                for v in product(*(range(q[e]%2,q[e]+1,2) for e in keys)):
                    w=Counter(dict(zip(keys,v)))
                    if sum(w[e] for e in keys if e[0]=='D')>=sum(e[0]=='D' for e in packet):continue
                    if case=='split' and (w['B12']!=2 or w['B45']!=2):continue
                    if case=='mixed' and (w['D13']!=2 or w['B13']!=2):continue
                    J=sum(w[e] for e in keys if e[0] in 'BCDX')
                    S=sum(w[e] for e in keys if e[0]=='S')
                    if J>S+w['Z']:continue
                    yield tuple(sorted(w.elements()))

@lru_cache(None)
def change(order, sign, psi, event):
    kind,s=event[0],event[1:]
    if kind=='Z':return order,-sign,psi,False
    k=len(s)
    left=set(s)==set(order[:k])
    if not left and set(s)!=set(order[-k:]):return
    row=order if left else order[::-1]
    a,b=row[:k],row[k:]
    positive=False
    if k==1:
        eps=-1 if left else 1
        if s in '123' and (sign!=1 or psi!=eps):return
        if kind=='S' and sign==-1:
            positive=True
            if psi!=-eps:return
    elif sign!=-1:return
    if kind in 'BX':a=a[::-1]
    if kind in 'SBDXR':b=b[::-1]
    return ((a+b) if left else (a+b)[::-1],
            -sign if kind in 'SBCDX' else sign,
            -psi if kind in 'SBXR' else psi, positive)

def count(multiset,need):
    def visit(o,u,psi,pending,goal,positive):
        if not pending:
            return int((o,u,psi)==(goal,1,1) and (positive or not need))
        r=0
        for j,t in enumerate(pending):
            if j and t==pending[j-1]:continue
            step=change(o,u,psi,t)
            if step:
                r+=visit(*step[:3],pending[:j]+pending[j+1:],goal,positive or step[-1])
        return r
    pending=tuple(e for e in multiset if e!='S1')
    return sum(visit('1'+''.join(p),-1,1,pending,''.join(p)+'1',False)
               for p in permutations('2345'))

if __name__ == '__main__':
    for i,case in [(0,'double'),(1,'double'),(0,'split'),(1,'mixed')]:
        words=set(multisets(i,case))
        paths=sum(count(w,case=='double') for w in words)
        print(profiles[i],case,len(words),'multisets,',paths,'paths')
        assert words and not paths
