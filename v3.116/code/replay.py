"""Run the exact checks in a temporary directory and compare regenerated data."""
import limit
from pathlib import Path
import hashlib, os, sys, subprocess, zipfile
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]
def sha(b):
    return hashlib.sha256(b).hexdigest()
def inherited():
    records=(ROOT/'data/source_sha256.txt').read_text('ascii').splitlines()
    assert len(records)==8
    folder=Path(sys.argv[1]) if len(sys.argv)==2 else None
    for r in records:
        h,dest,archive,origin=r.split('  ')
        if dest=='-':
            if folder:assert sha((folder/archive).read_bytes())==h
        else:
            x=(ROOT/dest).read_bytes()
            assert sha(x)==h
            if folder:
                with zipfile.ZipFile(folder/archive) as z:
                    assert z.read(origin)==x
    print("Seven inherited files verified"+(" against the v3.115 release ZIP." if folder else " against listed hashes."),flush=True)
def main():
    assert len(sys.argv)<=2
    inherited()
    env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    with TemporaryDirectory() as td:
        for name in ('cases116','join116','audit116','joint116','section4_check','algebra116','balance116','residual116','weight116','common116','documents'):
            cmd=[sys.executable,'-B',str(ROOT/'code'/(name+'.py'))]
            if name=='join116':
                cmd.append(str(Path(td)/'assignments.tsv'))
            r=subprocess.run(cmd,cwd=td,env=env,stdout=subprocess.PIPE,check=True)
            assert r.stdout.replace(b'\r\n',b'\n')==(ROOT/'results'/(name+'.log')).read_bytes(),name
            if name=='cases116':
                for f in ('assignments.tsv','rays.tsv','cones.tsv'):
                    assert (Path(td)/f).read_bytes()==(ROOT/'results'/f).read_bytes(),f
                print('All 4588 assignments, 431 rays and 1161 incidence records match.',flush=True)
            print(name,'matched',flush=True)
    print('All eleven logs agree.')
if __name__=='__main__':main()
