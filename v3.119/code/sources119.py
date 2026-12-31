"""Seven inherited members from two exact archives."""
import limit
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
import sys
root=Path(__file__).resolve().parents[1]
def check(folder=None):
    listed=(root/'data/sources.sha256').read_text('ascii').splitlines()
    assert len(listed)==9
    count=0
    for section in (listed[:6],listed[6:]):
        ref,name=section[0].split('  ')
        if folder:
            path=folder/name
            assert sha256(path.read_bytes()).hexdigest()==ref
        for item in section[1:]:
            ref2,name2=item.split('  ')
            x=(root/name2).read_bytes()
            assert sha256(x).hexdigest()==ref2,name2
            if folder:
                with ZipFile(path) as zp:assert x==zp.read(name2)
            count+=1
        print(name,ref,len(section)-1,'members')
    assert count==7
    print('7 inherited members checked.')
if __name__=='__main__':
    assert len(sys.argv)<=2
    check(Path(sys.argv[1]) if len(sys.argv)==2 else None)
