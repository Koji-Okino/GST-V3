"""Validate every digest and reject unexpected archive files."""
import limit
from pathlib import Path
import hashlib, sys, zipfile
root=Path(__file__).resolve().parents[1]
manifest='SHA256SUMS.txt'
paths={p.relative_to(root).as_posix():p for p in root.rglob('*') if p.is_file()}
def check():
    names=[]
    for line in paths[manifest].read_text('ascii').splitlines():
        sha,name=line.split('  ')
        names.append(name)
        assert hashlib.sha256(paths[name].read_bytes()).hexdigest()==sha,name
    assert names==sorted(set(paths)-{manifest})
    print('Verified all',len(names),'digests and the complete file list.')
    if len(sys.argv)==2:
        with zipfile.ZipFile(sys.argv[1]) as z:
            assert sorted(z.namelist())==sorted(paths)
            assert z.testzip() is None
            for n,p in paths.items():
                assert z.read(n)==p.read_bytes(),n
        print('Verified all',len(paths),'ZIP members against the extracted files.')
    else:
        assert len(sys.argv)==1
if __name__=='__main__':check()
