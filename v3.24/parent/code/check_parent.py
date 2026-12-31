"""Byte checks against the final v3.22 scientific inputs and optional archive."""
from pathlib import Path
import json, hashlib, sys, zipfile
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
if not __debug__:raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parents[1]
data=json.loads((root/'data/parent.json').read_bytes())
expected={r['path']:r for r in data['files']}
actual={p.relative_to(root/'parent').as_posix():p for p in (root/'parent').rglob('*') if p.is_file()}
assert set(actual)==set(expected) and len(actual)==269
for name,p in actual.items():
    b=p.read_bytes();assert len(b)==expected[name]['bytes'] and hashlib.sha256(b).hexdigest()==expected[name]['sha256']
if len(sys.argv)>1:
    p=Path(sys.argv[1]);assert hashlib.sha256(p.read_bytes()).hexdigest()==data['sha256']
    with zipfile.ZipFile(p) as z:
        assert all(z.read(name)==p.read_bytes() for name,p in actual.items())
print('PASS 269 unchanged inherited files')
