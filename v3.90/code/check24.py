from pathlib import Path
from collections import Counter
from itertools import combinations
root=Path(__file__).resolve().parents[1]
edges=[''.join(t)for t in combinations('12345',2)]
splits=list('12345')+edges
first='111100121121223'
second='111100112112223'
profiles=dict()
for p,q,n in map(str.split,(root/'data/candidates.txt').read_text().splitlines()):
 if p in (first,second):
  profiles[p]=(dict(zip(splits,map(int,p))),dict(zip(edges,map(int,q))),int(n))
rows=[s.split() for s in (root/'data/survivors.txt').read_text().splitlines()]
for p,(m,res,n) in profiles.items():
 words=[w for t,w in rows if t==p]
 assert len(words)==n
 for e in edges:
  assert res[e]==9-sum(v for k,v in m.items() if len(set(e)&set(k))!=1)
 for i in '1235':
  terms={k for k in splits if sum(2 if j==i else 1 if j=='4' else -1 for j in k)==0}
  assert terms=={''.join(sorted((j,'4')))for j in '1235' if i!=j}
 if p==first:
  assert words=='AGCJBLdoi AGCJBLODi AIdolbjcg AIODlbjcg'.split()
  for w in words:
   s=w.upper()
   assert s.count('G')==1
   u=s[s.index('G')+1:]+s[:s.index('G')]
   assert u in ('CJBLDOIA','CJBLODIA') or u[::-1] in ('CJBLDOIA','CJBLODIA')
  assert all(not res[e] for e in edges if '4' not in e)
 if p==second:
  assert n==20 and all(set(w.upper()).isdisjoint('LN')for w in words)
  for a in '12':
   c=dict(zip('12345',(int(a=='1'),int(a=='2'),-1,1,-1)))
   roots={k for k in splits if sum(c[j] for j in k)==0}
   assert roots==set(('2 13 15 34 45' if a=='1' else '1 23 25 34 45').split())
   assert sum(m[k]for k in roots)==9
 print(p,'verified',len(words),'words')
