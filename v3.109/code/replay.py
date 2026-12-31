"""Replay from a clean temporary directory. Optionally verify against v3.108."""
import limit
import sys,zipfile,hashlib,tempfile,subprocess
from pathlib import Path

root=Path(__file__).resolve().parents[1]
results=root/'results'
def digest(b):return hashlib.sha256(b).hexdigest()

def prior():
    source=(root/'data/source_sha256.txt').read_text('ascii').splitlines()
    entries=[tuple(s.split('  ')) for s in source]
    sha,name=entries.pop(0)
    assert name=='GST_v3.108_distribution.zip'
    assert len(entries)==len(set(n for h,n in entries))==15
    for h,n in entries:assert digest((root/n).read_bytes())==h,n
    print('15 inherited files agree with the recorded digests.',flush=True)
    if len(sys.argv)==2:
        old=Path(sys.argv[1])
        assert digest(old.read_bytes())==sha
        with zipfile.ZipFile(old) as z:
            for h,n in entries:assert z.read(n)==(root/n).read_bytes(),n
        print('v3.108 archive SHA-256 and 15 inherited byte sequences verified.',flush=True)

def replay():
    with tempfile.TemporaryDirectory() as folder:
        out=Path(folder)
        for name in ('example','two','counts','separate','grid','documents','trace','recheck','motion'):
            args=[sys.executable,'-B',str(root/'code'/(name+'.py'))]
            if name=='motion':args.append(folder)
            proc=subprocess.run(args,cwd=out,stdout=subprocess.PIPE,check=True)
            log=proc.stdout.replace(b'\r\n',b'\n')
            assert log==(results/(name+'.log')).read_bytes(),name
            print(name,'log matches.',flush=True)
        tables={p.name:p for p in out.glob('*.tsv')}
        expect=['square62','remaining59','initial12']+[x+n for x in ('checked','stages','deletions') for n in ('11','12')]
        assert set(tables)=={x+'.tsv' for x in expect}
        for n,p in tables.items():assert p.read_bytes()==(results/n).read_bytes(),n
        print('All 9 regenerated TSVs match byte for byte.')
if __name__=='__main__':
    if len(sys.argv)>2: raise SystemExit('Usage: python -B code/replay.py [v3.108_ZIP]')
    prior()
    replay()
