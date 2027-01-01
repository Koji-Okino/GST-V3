import hashlib,resource,sys,zipfile,json
from pathlib import Path
resource.setrlimit(resource.RLIMIT_AS,(27500000000,27500000000))
if not __debug__:raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parents[1]
inputs=json.loads((root/'data/parent.json').read_bytes())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for k,h in inputs.items():assert sha(root/'parent'/k)==h,k
print('PASS',len(inputs),'inherited files against v3.16 manifest subset')
if len(sys.argv)==2:
    path=Path(sys.argv[1])
    assert sha(path)=='51ee5bc2fc1fc042e71358f71d7948b89c85eb34c1921bf83e2b678cc95394eb'
    with zipfile.ZipFile(path) as f:
        for k in inputs:assert f.read(k)==(root/'parent'/k).read_bytes(),k
    print('PASS original v3.16 ZIP and',len(inputs),'byte strings')
