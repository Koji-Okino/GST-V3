import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import json,time
from pathlib import Path
from functools import lru_cache
pairs=[r['removed'] for r in json.load(open('v312_explore/pair_repairs.json'))]
extra=[r['removed'] for r in json.load(open('v312_explore/mincore_witnesses.json'))]
sets=[sum(1<<v for v in E) for E in pairs+extra]
def norm(edges):
 out=[]
 for e in sorted(set(edges),key=lambda x:(x.bit_count(),x)):
  if not any(e&f==f for f in out):out.append(e)
 return tuple(out)
proof={};count=0;start=time.monotonic()
@lru_cache(None)
def visit(E,k):
 global count
 count+=1
 if count%10000==0:print(count,time.monotonic()-start,flush=True)
 key=str(k)+':'+','.join(map(str,E))
 if not E:return True
 packing=[];union=0
 for e in E:
  if e&union==0:packing.append(e);union|=e
 if len(packing)>k:proof[key]={'kind':'packing','sets':packing};return False
 C=E[0];children=[]
 for v in range(140):
  if C>>v&1:
   sub=norm(e for e in E if not (e>>v&1))
   if visit(sub,k-1):return True
   children.append([v,str(k-1)+':'+','.join(map(str,sub))])
 proof[key]={'kind':'branch','edge':C,'children':children};return False
E=norm(sets);result=visit(E,16)
print('result',result,'nodes',count,'sec',time.monotonic()-start,flush=True)
assert not result
Path('v312_explore/lower_bound.json').write_text(json.dumps({'edges':pairs+extra,'budget':16,'root':str(16)+':'+','.join(map(str,E)),'proof':proof},separators=(',',':')))
