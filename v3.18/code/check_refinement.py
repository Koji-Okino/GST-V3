"""Resolve the distinction between the old finite witness menu and full reductions."""
from common import *
from aggregate import polynomial

def main():
 local=records();source=TEMPLATES[2]
 old=set(prev.realize(source))
 new=set(polynomial([local[a] for a in source+FIXED]))
 assert old<new and len(old)==980 and len(new)==1066 and len(new-old)==86
 for i,a in enumerate(source):
  actual={len(t['endpoints']) for t in local[a]}
  listed=set(prev.menu(a))
  if i==6:assert listed=={1,2,5,6} and actual==set(range(1,7))
  else:assert listed==actual
 examples=[]
 for degree in (3,4):
  chosen=next(t for t in local[source[6]] if len(t['endpoints'])==degree)
  vals=[prev.bad[a] for a in source];vals[6]=chosen['failures']
  changes=[dict(position=6,failures=sorted(chosen['failures']),endpoints=list(chosen['endpoints']),labels=chosen['labels'])]
  for position in (3,7):
   option=next(t for t in local[source[position]] if len(t['endpoints'])==3)
   vals[position]=option['failures']
   changes.append(dict(position=position,failures=sorted(option['failures']),endpoints=list(option['endpoints']),labels=option['labels']))
  assert all(v<=prev.bad[a] for v,a in zip(vals,source))
  prev.verify_edges(vals+[prev.bad[a] for a in prev.rest])
  shape=sorted(len(prev.endpoints(v)) for v in vals if len(prev.endpoints(v))>1)
  assert tuple(shape) in new-old
  examples.append(dict(q4_choices=degree,degree=prod(shape),shape=shape,pattern_mask=chosen['mask'],
   failures=sorted(chosen['failures']),endpoints=list(chosen['endpoints']),labels=chosen['labels'],changes=changes))
 emit('data/refinement.json',dict(old_menu_shapes=980,complete_shapes=1066,additional_shapes=[list(s) for s in sorted(new-old)],examples=examples))
 print('PASS 86 additional source-III shapes; explicit 3- and 4-choice records')
 print('PASS two direct covering checks: minimum residual hitting size 17, exactly 204 obstructions')

if __name__=='__main__':main()
