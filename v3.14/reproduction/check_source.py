"""Optional comparison to the v3.13 distribution ZIP named on the command line."""
import csv, hashlib, json, resource, sys, zipfile
from pathlib import Path
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
if not __debug__:
    raise RuntimeError("Use assertions")
root=Path(__file__).resolve().parents[1]
sha=lambda data:hashlib.sha256(data).hexdigest()
s=Path(sys.argv[1])
assert sha(s.read_bytes())=='f709f72c511c77f4396505f695c3e9efd7c910af1e4904a7cc9b717fca6acde7'
with zipfile.ZipFile(s) as z:
    entries=list(csv.DictReader((root/'SOURCES.csv').read_text().splitlines()))
    assert len(entries)==14
    for e in entries:
        data=z.read(e['source'])
        assert sha(data)==e['sha256']
        if e['mode']=='identical':
            assert data==(root/e['v314_path']).read_bytes()
        else:
            assert e['mode']=='extracted' and e['v314_path']=='upstream/records72.json'
    assert sum(e['mode']=='identical' for e in entries)==8
    load=lambda k:json.loads(z.read(k))
    ids=load('upstream/mandatory.json')['ids']
    rows=[(load('upstream/classification.json')['cells'][i]['labels'],6,[i]) for i in ids[:-1]]
    rows.append((load('upstream/one_cell.json')['seven']['labels'],7,[139]))
    for file in ('upstream/pair_repairs.json','upstream/mincore_witnesses.json','evidence/new_tables.json'):
        rows.extend((w['labels'],6,w['removed']) for w in load(file))
    assert len(rows)==72
    assert [dict(labels=a,bits=b,removed=c) for a,b,c in rows]==json.loads((root/'upstream/records72.json').read_text())
print('PASS archive source, 8 identical members, 72 rows from six source files')
