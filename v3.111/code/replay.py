"""Replay all computational checks and compare the regenerated tables."""
import limit
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib, os, subprocess, sys, zipfile

ROOT=Path(__file__).resolve().parents[1]
def sha(data):
    return hashlib.sha256(data).hexdigest()


def source(old):
    lines=(ROOT/'data/source_sha256.txt').read_text("ascii").splitlines()
    head,*records=[line.split('  ') for line in lines]
    assert head==['c34d59d27e91998a98bb8fa8ecdad9da2d16aca9e9c2747cbfd056d4916fff99',
                  'GST_v3.110_distribution.zip']
    assert len(records)==6
    for h,new,original in records:
        assert sha((ROOT/new).read_bytes())==h
    if old:
        assert sha(old.read_bytes())==head[0]
        with zipfile.ZipFile(old) as f:
            for h,new,original in records:
                assert f.read(original)==(ROOT/new).read_bytes()
        print("Compared v3.110 ZIP and all six inherited files.",flush=True)
    else:
        print("Verified all six inherited digests.",flush=True)


def main():
    assert len(sys.argv)<=2
    source(Path(sys.argv[1]) if len(sys.argv)==2 else None)
    env=dict(os.environ,PYTHONUTF8="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
    with TemporaryDirectory() as td:
        dest=Path(td)/'tables'
        for name in ('movement','fan_check','audit','first','second','documents'):
            cmd=[sys.executable,'-B',str(ROOT/'code'/(name+'.py'))]
            if name=='movement':
                cmd.append(str(dest))
            elif name=='fan_check':
                cmd.append(str(dest/'final549.tsv'))
            result=subprocess.run(cmd,cwd=td,env=env,stdout=subprocess.PIPE,check=True)
            text=result.stdout.replace(b'\r\n',b'\n')
            if name=='movement':
                assert len(list(dest.iterdir()))==5
                for p in dest.iterdir():
                    assert p.read_bytes()==(ROOT/'results'/p.name).read_bytes()
            assert text==(ROOT/'results'/(name+'.log')).read_bytes(),name
            print(name,"matched",flush=True)
        assert len(list(dest.iterdir()))==6
        for p in dest.iterdir():
            assert p.read_bytes()==(ROOT/'results'/p.name).read_bytes(),p.name
    print("All six logs and all six regenerated tables agree.",flush=True)

if __name__=="__main__":
    main()
