"""Rebuild the disjunctive CNF and check the entire restricted hinted RUP trace."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
from tables import read,check_file,extensions,witnesses,ROOT
from family import family
import json,sys,hashlib
from collections import Counter

def build():
    I,_=witnesses()
    cells=family()[1]
    F=[I|p for p in extensions()]
    shared=set.intersection(*F)
    total=set.union(*F)
    assert len(shared)==30 and len(total)==49 and all(len(f)==38 for f in F)
    # A pair never has an h-prefix in common if h is at least its deadline.
    pairs=[(a,b) for a in range(45) for b in range(a+1,45)]
    due={(a,b):min((len(cells[i])-1).bit_length() for i in shared if a in cells[i] and b in cells[i]) for a,b in pairs}
    num=0;var={};db=[];stats=Counter()
    for h in range(1,7):
        for pair in pairs:
            if due[pair]<=h: continue
            num+=1;var[h,pair]=num;stats['equality_variables']+=1
            if h>1:
                db.append([-num,var[h-1,pair]])
                stats['refinement']+=1
        for a,b in pairs:
            for c in range(b+1,45):
                triangle=((a,b),(a,c),(b,c))
                if h>1 and not all((h-1,p) in var for p in triangle):continue
                now=[var[h,p] for p in triangle if (h,p) in var]
                parent=[] if h==1 else [-var[h-1,a_b] for a_b in ((a,b),(a,c))]
                db.append(parent+now)
                stats['binary_'+str(h)]+=1
                if len(now)==3:
                    u,v,w=now
                    db.extend([[u,-v,-w],[v,-w,-u],[w,-u,-v]])
                    stats['transitive']+=3
                if len(now)==2:
                    db.append([-now[0],-now[1]])
                    stats['transitive']+=1
    gate={}
    for i in sorted(total-shared):
        num+=1;gate[i]=num
        h=(len(cells[i])-1).bit_length()
        for a,b in pairs:
            if a in cells[i] and b in cells[i] and (h,(a,b)) in var:
                db.append([-num,-var[h,(a,b)]])
                stats['cell_guard']+=1
    stats['cell_variables']=len(gate)
    db.append(list(range(num+1,num+1+len(F))))
    stats['some_family']=1
    for f in F:
        num+=1
        for i in sorted(f-shared):
            db.append([-num,gate[i]])
            stats['choice_guard']+=1
    stats['choice_variables']=len(F)
    return num,db,dict(stats)

def verify_trace(clauses,trace,nv):
 assert trace and trace[-1]['clause']==[]
 db=[None]+clauses;total_hints=0;total_literals=0
 for row in trace:
  C=row['clause'];hints=row['hints']
  assert isinstance(C,list) and len(C)==len(set(C))
  assert all(type(l) is int and 0<abs(l)<=nv for l in C)
  assignment={-l for l in C};assert not any(-l in assignment for l in assignment)
  assert hints
  conflict=False
  for pos,cid in enumerate(hints):
   assert type(cid) is int and 0<cid<len(db),'Future or unknown clause'
   D=db[cid];assert not any(l in assignment for l in D),'Hint already satisfied'
   rest=[l for l in D if -l not in assignment]
   assert len(rest)<=1,'Hint is not unit or conflicting'
   if not rest:
    assert pos==len(hints)-1,'Hints after conflict'
    conflict=True;break
   assignment.add(rest[0])
  assert conflict,'No unit-propagation contradiction'
  db.append(C);total_hints+=len(hints);total_literals+=len(C)
 return dict(lemmas=len(trace),hints=total_hints,lemma_literals=total_literals)

def check():
    n,db,stats=build()
    proof=read('proofs/union_lrup.json')
    result=verify_trace(db,proof,n)
    def reject(seq):
        try:verify_trace(db,seq,n)
        except (AssertionError,IndexError,KeyError,TypeError):return 1
        raise AssertionError('Invalid trace accepted')
    blank={'clause':[],'hints':[]}
    tests=[[],[blank],[{'clause':[],'hints':[len(db)+1]}],
           [{'clause':[n+1],'hints':[1]},blank],proof[:1],
           [dict(clause=proof[0]['clause'],hints=proof[0]['hints'][:-1]),blank]]
    controls=sum(reject(t) for t in tests)
    s=f'p cnf {n} {len(db)}\n'+''.join(' '.join(map(str,row))+' 0\n' for row in db)
    return dict(variables=n,clauses=len(db),cnf_sha256=hashlib.sha256(s.encode()).hexdigest(),
                breakdown=stats,negative_controls=controls,**result)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    r=check()
    check_file('union_results.json',r)
    print(json.dumps(r,sort_keys=True))
