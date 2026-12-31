"""Check the bounds and the two short lists for further work."""
from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from csv import DictReader
from collections import Counter

root = Path(__file__).resolve().parents[1]

def table(name, n):
    with (root/name).open(encoding="ascii", newline="") as f:
        rows = list(DictReader(f, delimiter='\t'))
    assert len(rows) == n
    return rows

def key(r):
    return (r['profile'], r['observed'])

def dump(rows):
    assert rows
    return '\n'.join('\t'.join(line) for line in [list(rows[0]), *[list(r.values()) for r in rows]])+'\n'

def compute():
    before = table('data/five174.tsv',5166)
    prev8 = table('data/eight174.tsv',120)
    after = table('results/five175.tsv',5166)
    low = table('results/gap175.tsv',603)
    w = table('results/witnesses175.tsv',258)
    m = {r.split()[0] for r in (root/'data/minimum163.txt').read_text().splitlines()}
    assert len(m) == 14
    assert len({r['profile'] for r in after}) == 196
    assert {key(r) for r in prev8} == {key(r) for r in before if r['bound174']=='8'}
    assert len({key(r) for r in after})==len(after)
    moves, by_method, small = Counter(), Counter(), Counter()
    for a,b in zip(before,after,strict=True):
        assert key(a)==key(b) and a['bound174']==b['bound174']
        old,new = int(a['bound174']),int(b['bound175'])
        assert new<=old
        if old!=new:
            moves[old,new]+=1
            by_method[b['method'],old,new]+=1
        if a['profile'] in m:
            assert old==new
            small[new]+=1
    assert moves=={(5,4):19,(6,4):119,(8,4):49,(8,7):55}
    assert by_method=={('shared',5,4):19,('shared',6,4):119,('shared',8,4):49,
                       ('distinct',8,7):31,('mixed',8,7):21,('two-triples',8,7):3}
    assert small=={1:183,2:39,4:562}
    keep = [r for r in low if r['status'] in ('retained','outside')]
    assert len(keep)==478 and all(4<=int(r['E'])<=12 for r in keep)
    four = [r for r in keep if r['E']=='4']
    assert Counter(r['n'] for r in four)=={'12':3,'15':8}
    assert all('0' not in r['profile'][:5] for r in four)
    eight = [r for r in w if r['method'] in ('pending','collinear')]
    assert {key(r) for r in eight}=={key(r) for r in after if r['bound175']=='8'}
    assert len(eight)==16
    print("Profiles with E=4: 3 + 8. Remaining bounds of eight: 16.")
    print("Improved 19 + 119 + 49 + 55. Minimum case bounds unchanged: 183 + 39 + 562.")
    return {'four175':dump(four), 'eight175':dump(eight)}

if __name__=='__main__':
    for k,v in compute().items():
        assert (root/'results'/(k+'.tsv')).read_bytes()==v.encode('ascii')
