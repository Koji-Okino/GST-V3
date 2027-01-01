"""Rebuild the single counterexample formula for v3.17."""
import sys, json, hashlib, resource
from pathlib import Path
root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root/'parent/previous'))
from instance import ALL, I
from verify_proof import build as inherited_formula, verify_trace
from formulas import dimacs

def read_rules():
    return json.loads((root/'data/exclusions.json').read_text())

def build():
    # Keep the prefix partition axioms and positive guards from v3.14.
    _, db, stats = inherited_formula()
    end = sum(stats[k] for k in ('refinement','transitive','cell_guard')) + sum(stats['binary_'+str(d)] for d in range(1,7))
    assert end==205132
    db = db[:end]
    gate = {i:3811+t for t,i in enumerate(sorted(ALL-I))}
    collisions = {k:[] for k in gate.values()}
    for a,b in db[end-stats['cell_guard']:]:
        assert -a in collisions and 1<=-b<=3810
        collisions[-a].append(-b)
    for g,terms in collisions.items():
        db.append([g]+terms)
    tests = [(set(w),set(r)) for items in read_rules().values() for w,r in items]
    top = max(gate.values())
    db.append(list(range(top+1,top+1+len(tests))))
    for w,r in tests:
        assert I<=r<=ALL and w<=ALL-r and w
        top+=1
        db.extend([ -top,gate[c]] for c in sorted(r-I))
        db.extend([ -top,-gate[c]] for c in sorted(w))
    return top, db

def main():
    n,db=build()
    assert n==3966 and len(db)==206107
    assert max(abs(x) for row in db for x in row)==n
    assert all(row and len({abs(x) for x in row})==len(row) and 0 not in row for row in db)
    raw=(root/'proofs/exclusions.json').read_bytes()
    trace=json.loads(raw)
    hints=verify_trace(db,trace,n)
    meta=json.loads((root/'discovery/generation.json').read_bytes())
    assert all(meta[k]==v for k,v in hints.items())
    assert hashlib.sha256(dimacs(n,db)).hexdigest()==meta['cnf_sha256']
    assert hashlib.sha256(raw).hexdigest()==meta['proof_sha256']
    blank={'clause':[],'hints':[]}
    controls=[[],[blank],[{'clause':[],'hints':[len(db)+1]}],
              [{'clause':[n+1],'hints':[1]},blank],trace[:1],
              [dict(clause=trace[0]['clause'],hints=trace[0]['hints'][:-1]),blank]]
    for t in controls:
        try:verify_trace(db,t,n)
        except AssertionError:continue
        raise AssertionError('invalid proof accepted')
    print('PASS 37 exclusions',n,'variables',len(db),'clauses',hints,'six negative controls')
if __name__=='__main__':main()
