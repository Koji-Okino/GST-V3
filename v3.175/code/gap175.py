"""Necessary tests for gap six, starting with the table of v3.174."""
from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from itertools import combinations
from collections import Counter
from csv import DictReader

base = Path(__file__).resolve().parents[1]
V = '12345'
pairs = list(map(''.join, combinations(V, 2)))
labels = list(V) + pairs

def match(missing, residual):
    if not missing:
        return ()
    for t in combinations(V.replace(missing[0], ''), 3):
        used = Counter(map(''.join, combinations(t, 2)))
        if used <= residual:
            tail = match(missing[1:], residual - used)
            if tail is not None:
                return (''.join(t),) + tail

def evaluate():
    with (base/'data/collisions174.tsv').open() as f:
        rows = list(DictReader(f, delimiter='\t'))
    assert len(rows)==len({(r['n'],r['profile']) for r in rows})==615
    out=['n\tA\tE\tprofile\tstatus\ttriangles']
    counts = Counter()
    for row in rows:
        if row['status']=='fail':
            continue
        n,p=int(row['n']),row['profile']
        w=dict(zip(labels,map(int,p),strict=True))
        A=sum(w[i] for i in V)
        Q=Counter({e:n-sum(w[s] for s in labels if len(set(e)&set(s))!=1) for e in pairs})
        E=Q.total()
        assert min(Q.values())>=0 and E==2*(n//3+4-A)
        missing=[i for i in V if w[i]==0]
        witness='-'
        if A<5:
            assert row['status']=='outside'
            status='outside'
        else:
            assert row['status']=='pass'
            tries=[(ij,match(missing,Q-Counter([ij]))) for ij in pairs if w[ij] and Q[ij]]
            sol=next(((e,t) for e,t in tries if t is not None),None)
            if sol is None:
                status='residue'
            elif E==2:
                assert n==15 and p in ('112224333333111','111233422422321')
                status='parity' if p.startswith('112') else 'elimination'
            else:
                status='retained'
                witness=' '.join(sol[1]) or '-'
        counts[n,status]+=1
        out.append('\t'.join(map(str,(n,A,E,p,status,witness))))
    assert len(out)==604
    print('n outside residue parity elimination retained')
    for n in (12,15):
        print(n,*(counts[n,s] for s in ('outside','residue','parity','elimination','retained')))
    return '\n'.join(out)+'\n'

if __name__=='__main__':
    assert (base/'results/gap175.tsv').read_bytes()==evaluate().encode('ascii')
