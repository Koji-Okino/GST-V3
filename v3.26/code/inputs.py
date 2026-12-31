"""Offline input tests, with optional byte check against archived files."""
from base import *
from zipfile import ZipFile
meta=load('data/sources_sha256.json')
assert all(sha((ROOT/'data'/n).read_bytes())==h for n,h in meta['members'].items())
assert len({(row['upper'], row['lower']) for row in rows}) == len(rows)
assert len(var) == 23 and set(var) <= set(range(len(rows)))
for r,row in enumerate(rows):
    for sides in var.get(r, [row['sides']]):
        assert len(sides)==2 and sides[0] != sides[1]
        for t in sides:
            assert t[0]==rows[r]['upper'] and t[-1]==rows[r]['lower']
            assert 2<=len(t)-1<=4 and tuple(t) in paths(t[0],t[-1])
assert all(len(t)==65 for t in src.values())
print('PASS 5 inputs, 593 vertices, 771 rows, 3 sources, 4458050224128 rule systems')
if len(sys.argv)>1:
    assert len(sys.argv) in (3,4)
    a,b=map(Path,sys.argv[1:3])
    assert sha(a.read_bytes())==meta['archive_sha256']
    with ZipFile(a) as z:
        assert len(z.namelist())==len(set(z.namelist()))==40
        lines=z.read('SHA256SUMS.txt').decode().splitlines()
        H={n:h for h,n in (s.split('  ',1) for s in lines)}
        assert len(H)==len(lines)==39 and set(H)|{'SHA256SUMS.txt'}==set(z.namelist())
        assert all(sha(z.read(n))==h for n,h in H.items())
        assert b.read_bytes()==z.read('GST_v3.25_EN.pdf') and sha(b.read_bytes())==meta['standalone_sha256']
        for n in meta['members']:
            if n!='caps.json':
                assert z.read('data/'+n)==(ROOT/'data'/n).read_bytes()
    print('PASS v3.25 ZIP, all 39 hashes, standalone PDF and 4 inherited inputs')
    if len(sys.argv)==4:
        p=Path(sys.argv[3])
        assert sha(p.read_bytes())=='71fff3c3e50acdf1c0d6a8158b826293de8c2ecefbba7a9b7440a20a877252f6'
        with ZipFile(p) as z:
            assert z.read('parent/'*6+'data/caps.json')==(ROOT/'data/caps.json').read_bytes()
            r=json.loads(z.read('parent/'*5+'examples/source_I_shortest.json'))
            assert [V.index(frozenset(x['failures'])) for x in r['records']]==src['I']
        print('PASS v3.18 caps and all source I vertices via the retained v3.24 archive')
