"""Compare v3.24 release bytes, included PDF, checksums and all five inputs."""
from model import *
def report(archive,standalone):
    pdf='GST_v3.24_EN.pdf'
    b=archive.read_bytes()
    assert sha(b)=='71fff3c3e50acdf1c0d6a8158b826293de8c2ecefbba7a9b7440a20a877252f6'
    with zipfile.ZipFile(archive) as z:
        assert len(z.namelist())==len(set(z.namelist()))==338
        raw=z.read(pdf)
        assert raw==standalone.read_bytes()
        m={n:h for h,n in [r.split('  ',1) for r in z.read('SHA256SUMS.txt').decode().splitlines()]}
        assert len(m)==337 and set(m)|{'SHA256SUMS.txt'}==set(z.namelist())
        for n,h in m.items():
            assert sha(z.read(n))==h
        for n,h in source['members'].items():
            assert z.read(n)==(ROOT/'data'/Path(n).name).read_bytes() and m[n]==h
    return dict(archive='GST_v3.24.zip',bytes=len(b),sha256=sha(b),files=338,manifest_matches=337,
                pdf=pdf,pdf_bytes=len(raw),pdf_sha256=sha(raw),standalone_matches=True,
                matching_inputs=source['members'])
if __name__=='__main__':
    assert len(sys.argv)==3,'Supply the v3.24 ZIP and standalone PDF'
    r=report(*map(Path,sys.argv[1:]))
    assert r==json.loads((ROOT/'results'/'release.json').read_bytes())
    print('PASS exact v3.24 ZIP, 337 digests, standalone PDF and five inputs')
