"""Alternative code for the new formulas and traces. It shares the finite inputs,
the group definitions, the mathematical encoding and the supplied traces."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from instance import *
from itertools import combinations as pairs_of
import gc

def local():
    nodes=list(combinations(range(45),2))
    pts=[(a,b) for a in range(9) for b in range(a,9)]
    family=set()
    for d in range(5):
        for c in range(d,9):
            family.add(tuple(i for i,(a,b) in enumerate(pts) if d<=a and b<=c))
            for j in range(c,9):
                family.add(tuple(i for i,(a,b) in enumerate(pts) if b==j and d<=a<=c))
    cells=sorted([q for q in family if len(q)>1],key=lambda x:(len(x),x))
    assert list(map(frozenset,cells))==CELLS
    db=[]
    parent={p:0 for p in nodes}
    top=0
    ids={}
    for h in range(1,7):
        must={p for j in I if len(cells[j])<=2**h for p in pairs_of(cells[j],2)}
        child={}
        for p in nodes:
            if p in must:continue
            top+=1
            child[p]=ids[h,p]=top
            if h>1:db.append([-top,parent[p]])
        for tri in combinations(range(45),3):
            ps=list(combinations(tri,2))
            if not all(p in parent for p in ps):continue
            x,y,z=[child.get(p,0) for p in ps]
            db.append([-parent[p] for p in ps[:2] if h>1]+[v for v in (x,y,z) if v])
            if x and y and z:
                db.extend([[x,-y,-z],[y,-z,-x],[z,-x,-y]])
            elif (bool(x)+bool(y)+bool(z))==2:
                db.append([-v for v in (x,y,z) if v])
        parent=child
    g={}
    for j,c in enumerate(cells):
        if j in I:continue
        top+=1
        g[j]=top
        h=(len(c)-1).bit_length()
        for p in pairs_of(c,2):
            if (h,p) in ids:db.append([-top,-ids[h,p]])
    cases=[]
    for k in [61,62]:
        for side in EXCLUDED[str(k)]:
            req=(U-set(side)-{k})|{k-28}
            cases.append([[g[i]] for i in sorted(req-I)])
    for tag,req in SLOTS.items():
        rows=[[g[i]] for i in sorted(req-I)]
        for v in V:
            if v.isdisjoint(req):
                rows.append([g[c] for c in sorted(v)])
        cases.append(rows)
    db.append(list(range(top+1,top+1+len(cases))))
    for rows in cases:
        top+=1
        db.extend([[-top]+row for row in rows])
    return top,db

def global_cnf():
    G=groups()
    ids=sorted(set(i for x in G.values() for t in x for i in t))
    idx={i:j+141 for j,i in enumerate(ids)}
    db=[[-idx[i]]+[c+1 for c in sorted(V[i])] for i in ids]
    off=140+len(ids)
    base=off
    options=[]
    for g in G.values():
        db.extend([[-off-t-1,idx[r]] for t,op in enumerate(g) for r in op])
        db.append([off+t+1 for t in range(len(g))])
        off+=len(g)
        options.extend(g)
    for a in F:
        db.append([-1-i for i in sorted(a) if i not in I])
    db.extend([[-i-1] for i in sorted(I)])
    for q in TESTS:
        safe={j for j in ids if not V[j]&q}
        db.append([base+1+i for i,t in enumerate(options) if safe.intersection(t)])
    for c in sorted(ALL-I):
        x=c+1
        db.append([-x,off+1])
        if off>base+len(options):
            db.extend([[-i,i+17] for i in range(off-16,off+1)])
            db.extend([[-x,-i,i+18] for i in range(off-16,off)])
            db.append([-x,-off])
        off+=17
    return off,db

def replay(name,fn):
    n,db=fn()
    have=load('data/proof_results.json')[name]
    assert (have['variables'],have['clauses'])==(n,len(db))
    dim='p cnf %d %d\n' % (n,len(db))+''.join(' '.join(str(i) for i in c+[0])+'\n' for c in db)
    assert sha(dim.encode())==have['cnf_sha256']
    proof=load('proofs/'+name+'.json')
    assert proof and not proof[-1]['clause']
    refs=0
    for step in proof:
        # Negate the proposed clause in a ternary truth array.
        assign=[0]*(n+1)
        for lit in step['clause']:
            assert 1<=abs(lit)<=n and not assign[abs(lit)]
            assign[abs(lit)]=-1 if lit>0 else 1
        hints=step['hints']
        assert hints
        for index,h in enumerate(hints):
            assert 1<=h<=len(db)
            refs+=1
            unit=0
            for lit in db[h-1]:
                val=assign[abs(lit)]
                assert val*lit<=0
                if not val:
                    assert not unit
                    unit=lit
            if unit:
                assign[abs(unit)]=1 if unit>0 else -1
            else:
                assert index+1==len(hints)
        assert not unit
        db.append(step['clause'])
    assert len(proof)==have['lemmas'] and refs==have['hints']
    print('PASS',name,'alternate CNF and replay',len(proof),refs,flush=True)

if __name__=='__main__':
    replay('global',global_cnf)
    gc.collect()
    replay('local',local)
