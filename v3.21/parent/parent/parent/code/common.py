"""Finite input, exact record counts, and the three disjoint source classes."""
import json,sys,resource,hashlib
from pathlib import Path
from collections import Counter
from math import prod,gcd
from functools import reduce
ROOT=Path(__file__).resolve().parents[1]
LIMIT=27_500_000_000
resource.setrlimit(resource.RLIMIT_AS,(LIMIT,LIMIT))
if not __debug__:raise RuntimeError('Keep Python assertions enabled')
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
sys.path.insert(0,str(ROOT/'parent/code'))
import construct as prev
sys.path.insert(0,str(ROOT/'code'))
V=prev.V; CELLS=prev.old.CELLS; ACTIVE=prev.active
TEMPLATES=prev.templates
FIXED=tuple((j,) for j in prev.old.FIXED if j!=20)
COUNTS=json.loads((ROOT/'parent/parent/data/counts.json').read_bytes())
W={int(k):v for k,v in COUNTS['ordinary'].items()}
BASIC=1<<62
assert all(n%BASIC==0 for n in W.values())
def load(n):return json.loads((ROOT/n).read_bytes())
def emit(n,x):
 b=(json.dumps(x,indent=2,sort_keys=True)+'\n').encode()
 if '--write' in sys.argv:(ROOT/n).write_bytes(b)
 assert (ROOT/n).read_bytes()==b,n
 print('PASS',n,flush=True)
def cellmask(c):return sum(1<<j for j in CELLS[c])
CAPS=load('data/caps.json')
assert [r['id'] for r in CAPS]==list(range(14))
assert {tuple(r['side']) for r in CAPS}=={a for row in TEMPLATES for a in row if len(a)>1}
for r in CAPS:assert r['failures']==sorted(prev.bad[tuple(r['side'])])
def line(r):
 req=sorted(set(range(140))-set(r['failures']))
 return ' '.join(map(str,[r['id'],len(req),len(r['failures'])]+[cellmask(c) for c in req+r['failures']]))+'\n'
def parse(text,witness=False):
 result={};current=None
 for line_ in text.splitlines():
  parts=line_.split()
  if parts[0]=='BEGIN':
   i,n,branches=map(int,parts[1:]);assert current is None and i not in result
   current=i;result[i]={'rows':[],'size':n}
  elif parts[0]=='END':
   assert int(parts[1])==current and len(result[current]['rows'])==result[current]['size'];current=None
  else:
   assert current is not None and len(parts)==(47 if witness else 2)
   m,n=map(int,parts[:2]);assert n>0
   result[current]['rows'].append((m,n,list(map(int,parts[2:])) if witness else None))
 assert current is None
 for r in result.values():
  ms=[x[0] for x in r['rows']];assert ms==sorted(set(ms))
 return result
def records():
 local={}
 for r in load('data/records.json'):
  side=tuple(r['side']);out=[]
  for t in r['patterns']:
   v=frozenset(t['failures']);e=tuple(t['endpoints']);n=t['labels_count'];labels=t['labels']
   assert prev.violations(labels)==v
   assert prev.endpoints(v)==e and e and set(e)<=set(side)
   assert n>0 and n%BASIC==0
   u=int(not(len(e)==1 and v==V[e[0]]))
   assert t['unreduced']==u
   if not u:assert n==W[e[0]]
   out.append(dict(failures=v,endpoints=e,weight=n,unreduced=u,labels=labels,mask=t['mask']))
  assert len({t['failures'] for t in out})==len(out)
  local[side]=out
 for j in ACTIVE-{20}:
  local[(j,)]=[dict(failures=V[j],endpoints=(j,),weight=W[j],unreduced=0,labels=prev.labels[(j,)],mask=None)]
 return local
def disjoint_classes(local):
 out=[]
 for i,source in enumerate(TEMPLATES):
  row=[local[a] for a in source+FIXED]
  if i==1:
   cap=prev.bad[TEMPLATES[0][6]]
   row[6]=[p for p in row[6] if not p['failures']<=cap]
  out.append(row)
 return out
def extension_factor(width):
 if not isinstance(width,int) or width<6:raise ValueError('Width must be an integer at least six')
 if width==6:return 1
 q=1<<(width-6)
 e=sum(n*q**(45-p-2*t)*(q-1)**(p+t)*(q-2)**t for p,t,n in COUNTS['exception'])
 return e*(1<<(45*65*(width-6)))
