"""Verify both new certificates. Only older clause addresses may be used."""
import gc
from formulas import *
from verify_proof import verify_trace

def test(name):
    n,db=BUILD[name]()
    assert n==max(abs(x) for row in db for x in row)
    assert all(row and 0 not in row and len(set(map(abs,row)))==len(row) for row in db)
    raw=(ROOT/('proofs/'+name+'.json')).read_bytes()
    trace=json.loads(raw)
    stats=verify_trace(db,trace,n)
    def reject(entries):
        try:verify_trace(db,entries,n)
        except (AssertionError,TypeError,ValueError,IndexError,KeyError):return
        raise AssertionError('Invalid proof accepted')
    empty={'clause':[],'hints':[]}
    for seq in ([],[empty],[{'clause':[],'hints':[len(db)+1]}],
                [{'clause':[n+1],'hints':[1]},empty],trace[:1],
                [dict(clause=trace[0]['clause'],hints=trace[0]['hints'][:-1]),empty]):
        reject(seq)
    report=dict(variables=n,clauses=len(db),cnf_sha256=sha(dimacs(n,db)),
                proof_sha256=sha(raw),**stats)
    regen=load('reproduction/generate_'+name+'.json')
    assert all(report[k]==regen[k] for k in report)
    print(name,report,flush=True)
    return dict(report,controls=6)

if __name__=='__main__':
    reports={}
    for name in BUILD:
        reports[name]=test(name)
        gc.collect()
    check('data/proof_results.json',reports)
