"""Verify the inherited inputs. Optional argument: folder containing v3.122."""
import limit
import sys
from zipfile import ZipFile
from hashlib import sha256
from pathlib import Path
root=Path(__file__).resolve().parents[1]
lines=(root/'data/sources.sha256').read_text('ascii').splitlines()
digest,archive=lines[0].split('  ')
assert digest=='7d50f4d6f340fef4e79e2f10c3842ac6f25f61045236529c2862fe2ba3a2b43e'
assert len(lines)==23 and len(sys.argv)<=2
source={}
for line in lines[1:]:
    d,n=line.split('  ')
    source[n]=(root/n).read_bytes()
    assert sha256(source[n]).hexdigest()==d,n
assert len(source)==22
if len(sys.argv)==2:
    path=Path(sys.argv[1])/archive
    assert sha256(path.read_bytes()).hexdigest()==digest
    with ZipFile(path) as z:
        for n,b in source.items():assert z.read(n)==b
print(archive,digest,len(source),'inherited members verified.')
