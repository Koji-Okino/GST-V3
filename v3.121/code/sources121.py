"""Verify the inherited inputs. Optional argument: folder containing v3.120."""
import limit
import sys
from zipfile import ZipFile
from hashlib import sha256
from pathlib import Path
root=Path(__file__).resolve().parents[1]
lines=(root/'data/sources.sha256').read_text('ascii').splitlines()
digest,archive=lines[0].split('  ')
assert digest=='4dfe3fdf2c45a088a98e8b7859ac21cbd59806270cae38da3e769eb50d5248f9'
assert len(lines)==17 and len(sys.argv)<=2
source={}
for line in lines[1:]:
    d,n=line.split('  ')
    source[n]=(root/n).read_bytes()
    assert sha256(source[n]).hexdigest()==d,n
assert len(source)==16
if len(sys.argv)==2:
    path=Path(sys.argv[1])/archive
    assert sha256(path.read_bytes()).hexdigest()==digest
    with ZipFile(path) as z:
        for n,b in source.items():assert z.read(n)==b
print(archive,digest,len(source),'inherited members verified.')
