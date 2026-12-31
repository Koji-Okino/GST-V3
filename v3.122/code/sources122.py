"""Verify the inherited inputs. Optional argument: folder containing v3.121."""
import limit
import sys
from zipfile import ZipFile
from hashlib import sha256
from pathlib import Path
root=Path(__file__).resolve().parents[1]
lines=(root/'data/sources.sha256').read_text('ascii').splitlines()
digest,archive=lines[0].split('  ')
assert digest=='aab04a8fb6468ea955edc57397339b669cea5611f3830602f1e02ab17f5d0146'
assert len(lines)==26 and len(sys.argv)<=2
source={}
for line in lines[1:]:
    d,n=line.split('  ')
    source[n]=(root/n).read_bytes()
    assert sha256(source[n]).hexdigest()==d,n
assert len(source)==25
if len(sys.argv)==2:
    path=Path(sys.argv[1])/archive
    assert sha256(path.read_bytes()).hexdigest()==digest
    with ZipFile(path) as z:
        for n,b in source.items():assert z.read(n)==b
print(archive,digest,len(source),'inherited members verified.')
