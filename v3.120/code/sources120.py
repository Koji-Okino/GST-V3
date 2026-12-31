"""Verify the mathematical inputs inherited from the final GST v3.119."""
import limit
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile
import sys
root=Path(__file__).resolve().parents[1]
lines=(root/'data/sources.sha256').read_text('ascii').splitlines()
digest,archive=lines[0].split('  ')
assert digest=='6d58e503ab689aab181d8c42a62869d48547d7e5dc0fef899ed239b5f6d201a3'
assert len(sys.argv)<=2 and len(lines)==11
src={}
for line in lines[1:]:
    sha,name=line.split('  ')
    src[name]=(root/name).read_bytes()
    assert sha256(src[name]).hexdigest()==sha,name
assert len(src)==10
if len(sys.argv)==2:
    path=Path(sys.argv[1])/archive
    assert sha256(path.read_bytes()).hexdigest()==digest
    with ZipFile(path) as zipfile:
        for name,b in src.items():assert zipfile.read(name)==b,name
print(archive,digest,'10 inherited members verified.')
