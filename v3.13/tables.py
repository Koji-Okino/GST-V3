"""Common readers for the supplied witnesses and extensions."""
import json,sys
from pathlib import Path
from family import family,violations
ROOT=Path(__file__).resolve().parent

def read(name):
    return json.loads((ROOT/name).read_text(encoding='utf-8'))

def check_file(name,payload):
    if not __debug__: raise RuntimeError('Enable Python assertions')
    if sys.argv[1:] not in ([],['--write-evidence']): raise SystemExit('Use [--write-evidence]')
    data=(json.dumps(payload,indent=2,sort_keys=True)+'\n').encode()
    path=ROOT/name
    if sys.argv[1:]: path.write_bytes(data)
    else: assert path.read_bytes()==data,name
    print('WROTE' if sys.argv[1:] else 'PASS',name,flush=True)

def witnesses():
    states,cells,names=family()
    D=read('upstream/classification.json')
    assert D['states']==[list(x) for x in states] and len(D['cells'])==len(cells)==140
    for i,r in enumerate(D['cells']):
        assert (r['id'],r['name'],r['vertices'],r['lower_bits'])==(i,names[i],sorted(cells[i]),(len(cells[i])-1).bit_length())
    I=read('upstream/mandatory.json')['ids']
    assert len(I)==len(set(I))==21 and I==sorted(I) and I[-1]==139 and len(cells[139])==45
    data=[]
    for i in I:
        if i==139: data.append((read('upstream/one_cell.json')['seven']['labels'],7,[139]))
        else: data.append((D['cells'][i]['labels'],6,[i]))
    for file,n in [('upstream/pair_repairs.json',17),('upstream/mincore_witnesses.json',25),('evidence/new_tables.json',9)]:
        rows=read(file)
        assert len(rows)==n
        for row in rows:
            assert row['removed'] and not set(row['removed']).intersection(I)
            data.append((row['labels'],6,row['removed']))
    for labels,bits,bad in data:
        assert violations(labels,cells,bits)==bad
    return set(I),data

def extensions():
    P=read('evidence/extensions.json')
    assert len(P)==204 and P==sorted(P)
    assert all(len(a)==17 and a==sorted(set(a)) and all(type(i) is int and 0<=i<140 for i in a) for a in P)
    assert len(set(tuple(x) for x in P))==204
    return list(map(frozenset,P))
