"""Verify the input and regenerate the certificates, survivors and tables."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import sys

from winding import ROOT, EDGES, degrees, test, count
from four import choose

DATA, OUT = ROOT/'data', ROOT/'results'
HASHES = {'candidates.txt':'307a26a6e4da311f19751402effec02445a8b3f8f45514079a6136d54da9e0df',
          'survivors.txt':'2209472c82d5af6ff52d7ee618c557be2b758fb482e0d68feafd8719213df028'}

def table(f):
    b = (DATA/f).read_bytes()
    assert sha256(b).hexdigest() == HASHES[f]
    return [tuple(x.split()) for x in b.decode('ascii').splitlines()]

def join(row):
    return ' '.join(map(str,row))

def run():
    rows = table('candidates.txt')
    pairs = table('survivors.txt')
    assert len(set(pairs)) == len(pairs) == 2930
    assert len(rows) == len(set(p for p,_,_ in rows)) == 17
    assert Counter(p for p,w in pairs) == {p:int(n) for p,q,n in rows}
    for p,q,n in rows:
        assert len(p)==15 and sum(map(int,p))==19
        assert q == ''.join(str(degrees(p)[e]) for e in EDGES)
    print('v3.90 input digests, profile counts and residual degrees verified.')
    keep, reject, audit, details, d4 = [], [], [], [], []
    tally, lengths, decisions = Counter(), Counter(), Counter()
    for i,(p,w) in enumerate(pairs,1):
        assert w.startswith('A') and set(w.upper()) <= set('ABCDEFGHIJKLMNO')
        omitted = [int(d)-w.upper().count(chr(j+65)) for j,d in enumerate(p)]
        assert all(x >= 0 and x%2 == 0 for x in omitted)
        case = test(p,w)
        if p.startswith('1111'):
            d4.append(join([w,choose(w)]))
            assert case
        if case is None:
            keep.append((p,w))
            continue
        cert, attempts = case
        assert attempts
        tally[cert[0]] += 1
        lengths[len(attempts)] += 1
        reject.append((p,w))
        audit.append(join([i,p,w,*cert,len(attempts)]))
        for z,v in sorted(attempts.items()):
            delta, kp, km, np, nm, cp, cm, rp, rm = v
            reason = 'negative' if min(rp,rm)<0 else 'hidden'
            if reason=='hidden':
                assert rp//4 + rm//4 < (cert[-1]-np-nm)//2
            assert kp+km == 2*cert[-2]+z.count('a')
            assert count(z,cert[-2],cert[-1])[-1] is False
            decisions[reason] += 1
            details.append(join([i,z,*v,reason]))
    assert not set(keep)&set(reject) and set(keep)|set(reject)==set(pairs)
    assert len(d4)==56 and all(not p.startswith('1111') for p,w in keep)
    assert Counter(t.split()[1] for t in d4)=={'FG':12,'FJ':12,'GJ':32}
    freq = Counter(p for p,w in keep)
    newrows = [(p,q,freq[p]) for p,q,n in rows if freq[p]]
    flow = [(p,q,int(n),int(n)-freq[p],freq[p]) for p,q,n in rows]
    for p,q,n in newrows:
        d = sum(map(int,p[:5]))
        assert d in (2,3) and set(p[5:])<=set('123')
        assert any(p[5+i]=='1' and p[int(a)-1]!=p[int(b)-1] for i,(a,b) in enumerate(EDGES))
        if d==3:
            assert p[5:7]=='11' and p[-1]=='2' and Counter(p[5:])=={'1':4,'2':6}
    assert (len(newrows),len(keep),len(reject))==(11,1366,1564)
    assert tally=={2:1366,4:192,6:6}
    print('Orders removed by first witness, by total number of endpoints:',sorted(tally.items()))
    print('Event rows:',len(details),'range per witness:',min(lengths),max(lengths))
    print('Reasons per event row:',sorted(decisions.items()))
    print('All 56 singleton-degree-four orders fail. Short proof groups: FG 12, FJ 12, GJ 32.')
    for p,q,n,x,k in flow:
        print(join([p,q,n,x,k]))
    print('Survivors by singleton degree:',sorted(Counter(sum(map(int,p[:5])) for p,w in keep).items()))
    print('Disjoint partition: 1564 excluded + 1366 retained = 2930. Profiles: 17 to 11.')
    tables = {'excluded.txt':list(map(join,reject)), 'survivors.txt':list(map(join,keep)),
              'candidates.txt':list(map(join,newrows)),'flow.txt':list(map(join,flow)),
              'certificates.txt':audit,'events.txt':details,'four.txt':d4}
    return {k: ('\n'.join(v)+'\n').encode('ascii') for k,v in tables.items()}

if __name__ == '__main__':
    files = run()
    if len(sys.argv)==3 and sys.argv[1]=='--export':
        dest=Path(sys.argv[2])
        dest.mkdir()
        for name,data in files.items():
            (dest/name).write_bytes(data)
    elif len(sys.argv)==1:
        for name,data in files.items():
            assert (OUT/name).read_bytes()==data, name
        print('All seven result tables agree byte for byte.')
    else:
        raise SystemExit('Usage: python -B code/verify.py [--export NEW_DIRECTORY]')
