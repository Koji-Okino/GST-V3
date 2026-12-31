from common import *
from select_cover import Selector
from copy import deepcopy

def verify(obj):
 rs=obj['records'];width=obj['width']
 for r in rs:
  labels=r['labels'];assert len(labels)==len(set(labels))==45 and all(type(n)==int and n>=0 and n.bit_length()<=width for n in labels)
  fail={i for i,c in enumerate(CELLS) if len({labels[j]%(1<<(len(c)-1).bit_length()) for j in c})<len(c)}
  assert fail==set(r['failures']) and prev.endpoints(frozenset(fail))==tuple(r['endpoints'])
 assert len({tuple(r['failures']) for r in rs})==len(rs)
 assert prod(len(r['endpoints']) for r in rs)==obj['degree']

def main():
 s=Selector();summary=load('data/summary.json');total=s.size();assert total==summary['total_profiles']
 for shape,n,w in load('data/shapes.json'):
  assert s.size(shape=shape)==n
  obj=s.select(n//2,shape=shape);verify(obj)
  assert s.rank(obj)==obj['global_index']
  again=s.select(obj['global_index']);assert [r['failures'] for r in obj['records']]==[r['failures'] for r in again['records']]
 for d,n,w in load('data/degrees.json'):
  assert s.size(degree=d)==n
  for index in (0,n-1):
   obj=s.select(index,7,degree=d);verify(obj);assert s.rank(obj)==obj['global_index']
 for width in (6,7,8):
  for index in (0,total//2,total-1):
   obj=s.select(index,width);verify(obj)
   obj['records'].reverse();assert s.rank(obj)==index
 examples=[s.select(0,6),s.select(total-1,8),s.select(0,7,degree=819200),s.select(1,6,degree=819200)]
 for i,obj in enumerate(examples):emit('examples/cover_'+str(i)+'.json',obj)
 # A unique reduced endpoint does not imply that the current records are reduced.
 chosen=[]
 for options in s.classes[0]:
  eligible=[t for t in options if len(t['endpoints'])==1]
  chosen.append(max(eligible,key=lambda t:(t['unreduced'],t['mask'] or 0)))
 unique=dict(width=6,records=[dict(failures=sorted(t['failures']),endpoints=list(t['endpoints']),labels=t['labels']) for t in chosen])
 unique['degree']=1;unique['unreduced_records']=sum(t['unreduced'] for t in chosen)
 assert unique['unreduced_records']==12
 unique['global_index']=s.rank(unique);verify(unique)
 assert [r['failures'] for r in s.select(unique['global_index'])['records']]==[r['failures'] for r in unique['records']]
 emit('examples/unique_endpoint_unreduced.json',unique)
 invalid=[lambda:s.select(-1),lambda:s.select(total),lambda:s.select(0,5),lambda:s.select(0,degree=7),
  lambda:s.select(0,degree=0),lambda:s.select(0,shape=[7]),lambda:s.select(0,shape=[2]*13),
  lambda:s.select(0,degree=2,shape=[2]),lambda:s.rank({'width':6,'records':[]})]
 q=s.select(0);q['records'][0]=deepcopy(q['records'][1]);invalid.append(lambda:s.rank(q))
 for f in invalid:
  try:f()
  except ValueError:pass
  else:raise AssertionError('Invalid input accepted')
 print('PASS all 1225 shape counts and indexed witnesses, all 158 degree counts and both ends')
 print('PASS widths 6/7/8, unordered ranking, 10 invalid requests')

if __name__=='__main__':main()
