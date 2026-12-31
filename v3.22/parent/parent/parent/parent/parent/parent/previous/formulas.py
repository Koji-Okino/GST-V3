"""The two counterexample formulas. The structural clauses come from v3.14."""
from instance import *
from verify_proof import build as old_formula

def local():
    _, old, stats = old_formula()
    head = stats['refinement'] + stats['transitive'] + sum(
        stats['binary_'+str(i)] for i in range(1,7))
    assert head == 204426 and stats['binary_6'] == 617
    gate = {c: 3811 + j for j,c in enumerate(sorted(ALL-I))}
    clauses = old[:head+stats['cell_guard']]
    assert len(clauses) == 205132 and max(gate.values()) == 3929
    tests = list(obligations())
    clauses.append(list(range(3930,3930+len(tests))))
    for choice,(_,req,parts) in enumerate(tests,3930):
        assert I <= req <= ALL
        clauses.extend([-choice, gate[c]] for c in sorted(req-I))
        for v in parts:
            assert v and not v & req
            clauses.append([-choice]+[gate[c] for c in sorted(v)])
    return 3929+len(tests), clauses

def bounded(clauses, top, cells, bound):
    # Forward counter. Row i has flags for at least 1,...,bound
    # chosen cells in the first i positions. Forbid an overflow.
    prev = []
    for c in cells:
        row = list(range(top+1, top+1+bound))
        top += bound
        clauses.append([-c,row[0]])
        if prev:
            for a,b in zip(prev,row):
                clauses.append([-a,b])
            for a,b in zip(prev,row[1:]):
                clauses.append([-c,-a,b])
            clauses.append([-c,-prev[-1]])
        prev = row
    return top

def global_check():
    # A query X hits all records of some option in every group.
    # Each recorded exclusion must fail to subsume the full box for X.
    G = groups()
    clauses = []
    rvars = {j:141+i for i,j in enumerate(sorted({j for opts in G.values()
                                                  for opt in opts for j in opt}))}
    for j,v in rvars.items():
        clauses.append([-v]+[c+1 for c in sorted(V[j])])
    top = max(rvars.values())
    acts = []
    for opts in G.values():
        col = []
        for opt in opts:
            top += 1
            col.append(top)
            acts.append((top,opt))
            clauses.extend([-top,rvars[j]] for j in opt)
        clauses.append(col)
    clauses.extend([-i-1 for i in sorted(a-I)] for a in F)
    clauses.extend([-i-1] for i in sorted(I))
    for q in TESTS:
        clauses.append([v for v,opt in acts if any(q.isdisjoint(V[j]) for j in opt)])
    top = bounded(clauses, top, [i+1 for i in sorted(ALL-I)], 17)
    return top, clauses

def dimacs(n, db):
    return (f'p cnf {n} {len(db)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in db)).encode()

BUILD={'local':local,'global':global_check}
