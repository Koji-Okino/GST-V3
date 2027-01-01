"""Rank and realize the counted profiles, optionally conditioned on degree or shape."""
from common import *
from functools import cache
import argparse

class Selector:
 def __init__(self):
  self.local=records();self.classes=disjoint_classes(self.local)
  self.hist=[[Counter(len(t['endpoints']) for t in opt) for opt in row] for row in self.classes]
 @cache
 def ways(self,c,i,state,kind):
  if i==65:return int(state==(() if kind=='shape' else 1))
  total=0
  for d,n in self.hist[c][i].items():
   s=self.step(state,d,kind)
   if s is not None:total+=n*self.ways(c,i+1,s,kind)
  return total
 @staticmethod
 def step(state,d,kind):
  if kind=='all':return 1
  if kind=='degree':return state//d if state%d==0 else None
  if d==1:return state
  if d not in state:return None
  p=list(state);p.remove(d);return tuple(p)
 def condition(self,degree=None,shape=None):
  if degree is not None and shape is not None:raise ValueError('Choose degree or shape, not both')
  if degree is not None:
   if type(degree)!=int or degree<1:raise ValueError('Degree must be a positive integer')
   return 'degree',degree
  if shape is not None:
   if len(shape)>12 or any(type(d)!=int or d not in (2,3,4,5,6,8) for d in shape):raise ValueError('Invalid shape')
   return 'shape',tuple(sorted(shape))
  return 'all',1
 def size(self,degree=None,shape=None):
  kind,state=self.condition(degree,shape)
  return sum(self.ways(c,0,state,kind) for c in range(3))
 def select(self,index,width=6,degree=None,shape=None):
  if type(index)!=int or type(width)!=int or width<6:raise ValueError('Use an integer index and width at least six')
  kind,state=self.condition(degree,shape);total=self.size(degree,shape)
  if not 0<=index<total:raise ValueError('Index outside the selected class')
  original=index
  for c in range(3):
   n=self.ways(c,0,state,kind)
   if index<n:break
   index-=n
  chosen=[]
  for i,options in enumerate(self.classes[c]):
   for t in options:
    nxt=self.step(state,len(t['endpoints']),kind)
    n=0 if nxt is None else self.ways(c,i+1,nxt,kind)
    if index>=n:index-=n;continue
    chosen.append(t);state=nxt;break
   else:raise AssertionError('Missing selection branch')
  assert index==0
  shape_out=sorted(len(t['endpoints']) for t in chosen if len(t['endpoints'])>1)
  rec=[dict(failures=sorted(t['failures']),endpoints=list(t['endpoints']),labels=t['labels']) for t in chosen]
  if width>=7:rec.append(dict(failures=[139],endpoints=[20],labels=prev.labels[(20,)]))
  result=dict(width=width,index=original,selection_kind=kind,class_size=total,source=['I','II_only','III'][c],
   shape=shape_out,degree=prod(shape_out),unreduced_records=sum(t['unreduced'] for t in chosen),records=rec)
  if degree is not None:result['requested_degree']=degree
  if shape is not None:result['requested_shape']=sorted(shape)
  result['global_index']=self.rank(result)
  return result
 def rank(self,obj):
  width=obj.get('width');rs=obj.get('records')
  if type(width)!=int or width<6 or not isinstance(rs,list) or len(rs)!=(65 if width==6 else 66):raise ValueError('Invalid width or record count')
  try:
   vv=[frozenset(t['failures']) for t in rs]
  except (KeyError,TypeError):raise ValueError('Supply record failure lists')
  if any(not v or any(type(c)!=int or not 0<=c<140 for c in v) for v in vv) or len(set(vv))!=len(vv):raise ValueError('Invalid or repeated failure sets')
  if width>=7:
   if frozenset({139}) not in vv:raise ValueError('Missing exceptional record')
   vv.remove(frozenset({139}))
  else:
   if any(139 in v for v in vv):raise ValueError('A six-bit record cannot fail on X')
  pool=set(vv);offset=0
  for c,row in enumerate(self.classes):
   selected=[]
   for options in row:
    matches=[i for i,t in enumerate(options) if t['failures'] in pool]
    if len(matches)!=1:break
    selected.append(matches[0])
   if len(selected)==65:
    assert {row[i][j]['failures'] for i,j in enumerate(selected)}==pool
    pos=0
    for i,j in enumerate(selected):pos+=j*self.ways(c,i+1,1,'all')
    return offset+pos
   offset+=self.ways(c,0,1,'all')
  raise ValueError('Profile is outside the three-source union')

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--width',type=int,default=6)
 p.add_argument('--index',default='0',help='Zero-based index or last')
 f=p.add_mutually_exclusive_group();f.add_argument('--degree',type=int);f.add_argument('--shape',type=int,nargs='*')
 p.add_argument('--rank',type=Path,help='Rank failure sets in a saved selector JSON; labels are not used')
 a=p.parse_args();s=Selector()
 try:
  if a.rank:
   print(s.rank(json.loads(a.rank.read_text())));return
  n=s.size(a.degree,a.shape);index=n-1 if a.index=='last' else int(a.index)
  obj=s.select(index,a.width,a.degree,a.shape)
 except (ValueError,KeyError,TypeError) as e:p.error(str(e))
 print(json.dumps(obj,indent=2))
if __name__=='__main__':main()
