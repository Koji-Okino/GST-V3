"""Reconstruct the explicit four-row contradiction on page 16 by interval parity."""
import limit
from collections import Counter
from itertools import combinations
letters='ABCDEFGHIJKLMNO'
blocks=list(combinations(range(5),1))+list(combinations(range(5),2))
degs=dict(zip(letters,map(int,'110002122212122')))
V=[(0,0,0,1,-1),(0,0,1,-1,0),(0,1,-1,-1,1),(0,1,1,-1,-1)]
word='MfagKiiB'
def check():
    total=Counter()
    for v,w,roots in zip(V,[-1,1,1,-1],[[],[],['u'],['v','w']]):
        def vis(c):
            s=sum(v[i] for i in blocks[letters.index(c.upper())])
            return s if c.isupper() else -s
        assert vis('H') and not sum(v)
        invisible=[a for a in letters if not vis(a) and degs[a]]
        hidden=[a for a in invisible if a not in word.upper()]
        n=9-sum(degs[a] for a in invisible)
        assert n==len(roots)
        row=Counter({a:1 for a in hidden})
        for j,l in enumerate(word):
            if l.upper() in invisible:row[j]=2 if l=='f' else 1
        marks={j:vis(l) for j,l in enumerate(word) if vis(l)}
        visible=[-1,*marks,8]
        marks.update({-1:vis('H'),8:vis('h')})
        intervals=[(a,b) for a,b in zip(visible,visible[1:]) if
                   marks[a]*marks[b]*(-1)**sum(row[k] for k in range(a+1,b))<0]
        assert len(intervals)==n
        if n==1:assert intervals==[(6,7)]
        if n==2:assert intervals==[(-1,1),(1,3)]
        row.update(roots)
        assert sum(row.values())+len(hidden)==9
        for c,m in row.items():total[c]+=m*w
        print(v,'forced intervals:',intervals)
    assert {c:m for c,m in total.items() if m}=={3:-1,5:1,6:1,'u':1,'v':-1,'w':-1}
    print('All hidden terms cancel. (x5-x3)+(x6-v)+(u-w) is positive.')
if __name__=='__main__':check()
