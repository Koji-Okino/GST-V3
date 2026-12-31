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
    assert len(records)==9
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
    print("Seven inherited files verified"+(" against two release ZIPs." if folder else " against listed hashes."),flush=True)
def main():
    assert len(sys.argv)<=2
    inherited()
    env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    with TemporaryDirectory() as td:
        out=Path(td)/'tables'
        assignments=Path(td)/'f_assignments.tsv'
        for name in ('graph','poles','f_support','orders','square','square_end','partials','boundary','degree112','audit','documents'):
            cmd=[sys.executable,'-B',str(ROOT/'code'/(name+'.py'))]
            if name=='graph':cmd.append(str(out))
            if name=='poles':cmd.append(str(out/'columns.tsv'))
            if name=='f_support':cmd.extend([str(ROOT/'data/survivors.txt'),str(assignments)])
            r=subprocess.run(cmd,cwd=td,env=env,stdout=subprocess.PIPE,check=True)
            assert r.stdout.replace(b'\r\n',b'\n')==(ROOT/'results'/(name+'.log')).read_bytes(),name
            if name=='graph':
                assert sorted(p.name for p in out.iterdir())==['columns.tsv','remaining14.tsv']
                for p in out.iterdir():
                    assert p.read_bytes()==(ROOT/'results'/p.name).read_bytes()
            if name=='f_support':
                assert assignments.read_bytes()==(ROOT/'data/f_assignments.tsv').read_bytes()
            print(name,"matched",flush=True)
    print('All eleven logs and three regenerated tables agree.')
if __name__=='__main__':main()
