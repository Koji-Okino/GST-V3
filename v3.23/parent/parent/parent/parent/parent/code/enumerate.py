"""Check both complete coefficient tables and construct a witness for every pattern."""
from common import *
import subprocess

def main():
 args=[x for x in sys.argv[1:] if x!='--write']
 if len(args)!=3:raise SystemExit('Use patterns-executable split-check-executable inherited-scalar-executable [--write]')
 payload=''.join(map(line,CAPS))
 a=parse(subprocess.run([args[0],'--witnesses'],input=payload,capture_output=True,text=True,check=True).stdout,True)
 b=parse(subprocess.run([args[1]],input=payload,capture_output=True,text=True,check=True).stdout)
 assert set(a)==set(b)==set(range(14))
 out=[]
 for cap in CAPS:
  i=cap['id'];assert [(m,n) for m,n,_ in a[i]['rows']]==[(m,n) for m,n,_ in b[i]['rows']]
  data=[]
  for m,n,labels in a[i]['rows']:
   assert m<(1<<len(cap['failures']))
   v=frozenset(c for k,c in enumerate(cap['failures']) if m>>k&1)
   assert prev.violations(labels)==v
   e=prev.endpoints(v);assert e and set(e)<=set(cap['side'])
   u=int(not(len(e)==1 and v==V[e[0]]))
   if not u:assert n==W[e[0]]
   data.append(dict(mask=m,failures=sorted(v),endpoints=list(e),labels_count=n,labels=labels,unreduced=u))
  assert any(set(t['failures'])==set(cap['failures']) for t in data)
  out.append(dict(id=i,side=cap['side'],cap=cap['failures'],patterns=data))
 # A separately inherited scalar counter checks all 14 totals.
 inp=''
 for cap in CAPS:
  req=sorted(set(range(140))-set(cap['failures']))
  inp+=' '.join(map(str,[cap['id'],len(req)]+[cellmask(c) for c in req]))+'\n'
 raw=subprocess.run([args[2]],input=inp,capture_output=True,text=True,check=True).stdout
 scalar={int(p[0]):int(p[1]) for p in map(str.split,raw.splitlines())}
 assert set(scalar)==set(range(14))
 for i in scalar:assert scalar[i]==sum(t['labels_count'] for t in out[i]['patterns'])
 # Counts for one exact violation set cannot depend on the enclosing cap.
 seen={}
 for r in out:
  for t in r['patterns']:
   key=tuple(t['failures']);assert key not in seen or seen[key]==t['labels_count'];seen[key]=t['labels_count']
 assert sum(len(r['patterns']) for r in out)==563
 # Check the other end of the label index on the first and last pattern of each cap.
 requests=[]; selection_input=''
 for cap in CAPS:
  for t in (out[cap['id']]['patterns'][0],out[cap['id']]['patterns'][-1]):
   selection_input+=line(cap)+str(t['mask'])+' '+str(t['labels_count']-1)+'\n'
   requests.append((cap,t))
 selected=subprocess.run([args[0],'--select'],input=selection_input,capture_output=True,text=True,check=True).stdout.splitlines()
 assert len(selected)==len(requests)==28
 last=[]
 for text,(cap,t) in zip(selected,requests):
  fields=text.split();assert len(fields)==48 and fields[0]=='LABEL'
  i,m=map(int,fields[1:3]);labels=list(map(int,fields[3:]))
  assert (i,m)==(cap['id'],t['mask']) and labels!=t['labels']
  assert prev.violations(labels)==frozenset(t['failures'])
  last.append(dict(cap=i,mask=m,index=t['labels_count']-1,labels=labels))
 emit('examples/last_labels.json',last)
 print('PASS 28 last-index label selections')
 emit('data/records.json',out)
 print('PASS 14 caps, 563 coefficient comparisons and 563 explicit 45-state witnesses')
 print('PASS 14 inherited scalar totals and',len(seen),'distinct violation sets')

if __name__=='__main__':main()
