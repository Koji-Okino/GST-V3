import resource
resource.setrlimit(resource.RLIMIT_AS,(27500000000,27500000000))
import json
from functools import lru_cache
from collections import Counter
from pathlib import Path
read=lambda s:json.load(open('release/evidence/'+s+'.json'))
I=set(read('mandatory')['ids'])
B=set(read('optimal_core')['core'])
W=read('pair_repairs')+read('mincore_witnesses')
def enum(edges,k=17):
 @lru_cache(None)
 def gen(E,k):
  if not E:return {frozenset()}
  used=0;n=0
  for e in E:
   if not e&used:
    used|=e;n+=1
    if n>k:return set()
  ans=set()
  e=E[0]
  while e:
   x=e&-e;e-=x
   for s in gen(tuple(a for a in E if not a&x),k-1):
    ans.add(s|{x.bit_length()-1})
  return ans
 return gen(tuple(sorted(set(sum(1<<x for x in e) for e in edges),key=lambda v:(v.bit_count(),v))),k)
if __name__=='__main__':
 P=enum([w['removed'] for w in W]);print(len(P),Counter(map(len,P)),Counter(v for s in P for v in s)); print('mandatory',I,'mincore',sorted(B-I))
 print('edges',[w['removed'] for w in W]);print('names',[(r['id'],r['name']) for r in json.load(open('release/upstream/classification.json'))['cells'] if any(r['id'] in s for s in P)])
