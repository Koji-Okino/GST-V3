"""Optional proof regeneration. Output is confined to a fresh directory."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import hashlib,json,subprocess,sys,time
from itertools import combinations
from pathlib import Path
import pysat
from pysat.solvers import Solver

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from model import targets, CELLS, ROOT


def encode():
    families=list(targets())
    common=set.intersection(*families)
    pairs=list(combinations(range(45),2))
    due=dict.fromkeys(pairs,6)
    for i in common:
        for p in combinations(sorted(CELLS[i]),2):
            due[p]=min(due[p],(len(CELLS[i])-1).bit_length())
    eq={}
    db=[]
    for depth in range(1,7):
        for p in pairs:
            if due[p]>depth:
                eq[depth,p]=len(eq)+1
                if depth>1:
                    db.append([-eq[depth,p],eq[depth-1,p]])
        for t in combinations(range(45),3):
            pp=list(combinations(t,2))
            if any(due[p]<depth for p in pp):
                continue
            child=[eq[depth,p] for p in pp if due[p]>depth]
            par=[-eq[depth-1,p] for p in pp[:2]] if depth>1 else []
            db.append(par+child)
            if len(child)==3:
                for j in range(3):
                    db.append([child[j],-child[(j+1)%3],-child[(j+2)%3]])
            if len(child)==2:
                db.append([-v for v in child])
    gates={}
    for i in sorted(set.union(*families)-common):
        gates[i]=len(eq)+len(gates)+1
        h=(len(CELLS[i])-1).bit_length()
        for p in combinations(sorted(CELLS[i]),2):
            if (h,p) in eq:
                db.append([-gates[i],-eq[h,p]])
    offset=len(eq)+len(gates)
    db.append(list(range(offset+1,offset+len(families)+1)))
    for j,a in enumerate(families,offset+1):
        for i in sorted(a-common):
            db.append([-j,gates[i]])
    return offset+len(families),db


def main(out):
    out.mkdir(exist_ok=False)
    n,db=encode()
    cnf=out/"cover.cnf"
    cnf.write_text(f"p cnf {n} {len(db)}\n"+"".join(" ".join(map(str,c))+" 0\n" for c in db))
    t=time.monotonic()
    with Solver(name="cadical195",bootstrap_with=db,with_proof=True) as s:
        s.configure({"elim":0,"probe":0,"subsume":0,"vivify":0,"sweep":0,"decompose":0})
        assert s.solve() is False
        raw=s.get_proof()
        print("UNSAT",s.accum_stats(),len(raw),"raw lines",flush=True)
    drup=out/"cover.drup"
    drup.write_text("\n".join(raw)+"\n")
    exe=out/"convert"
    subprocess.run(["g++","-std=c++17","-O3",str(root/"discovery/rup_hints.cpp"),"-o",str(exe)],check=True)
    proof=out/"cover_lrup.json"
    subprocess.run([str(exe),str(cnf),str(drup),str(proof)],check=True)
    from verify_proof import build,verify_trace
    n2,db2,_=build()
    assert n==n2 and db2==db
    summary=verify_trace(db2,json.loads(proof.read_text()),n)
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    record=dict(pysat=pysat.__version__,backend="cadical195",seconds=round(time.monotonic()-t,3),
        variables=n,clauses=len(db),raw_lines=len(raw),cnf_sha256=sha(cnf),proof_sha256=sha(proof),
        matches_supplied=proof.read_bytes()==(ROOT/"proofs/cover_lrup.json").read_bytes(),**summary)
    (out/"regeneration.json").write_text(json.dumps(record,indent=2)+"\n")
    print("PASS",record)


if __name__=="__main__":
    main(Path(sys.argv[1]).resolve())
