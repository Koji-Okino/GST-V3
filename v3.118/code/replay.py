"""Replay the tables and compare every mathematical check with its log."""
import limit
from pathlib import Path
import hashlib,os,sys,subprocess,zipfile
from tempfile import TemporaryDirectory
from contextlib import ExitStack
ROOT=Path(__file__).resolve().parents[1]
def sha(b):return hashlib.sha256(b).hexdigest()
jobs=('cases116','join116','section4_check','algebra116','common116','index117','pole117',
      'normalize117','nine117','last117','degree117','support118','reflection118','arithmetic118',
      'splits118','obstruction118','graph118','degree112','documents')
def inherited(folder):
    records=(ROOT/'data/source_sha256.txt').read_text('ascii').splitlines()
    assert len(records)==41
    dests=set()
    with ExitStack() as context:
        archives={}
        for r in records:
            h,dest,archive,origin=r.split('  ')
            if dest=='-':
                assert archive not in archives
                if folder:
                    assert sha((folder/archive).read_bytes())==h
                    archives[archive]=context.enter_context(zipfile.ZipFile(folder/archive))
                else:archives[archive]=None
            else:
                assert archive in archives and dest not in dests
                dests.add(dest)
                x=(ROOT/dest).read_bytes()
                assert sha(x)==h
                if folder:assert archives[archive].read(origin)==x
    assert len(dests)==39 and len(archives)==2
    print("39 inherited files matched"+(" to both release archives." if folder else " to listed hashes."),flush=True)
def main():
    assert len(sys.argv)<=2
    inherited(Path(sys.argv[1]) if len(sys.argv)==2 else None)
    env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    with TemporaryDirectory() as td:
        for name in jobs:
            cmd=[sys.executable,'-B',str(ROOT/'code'/(name+'.py'))]
            if name=='join116':cmd.append(str(Path(td)/'assignments.tsv'))
            r=subprocess.run(cmd,cwd=td,env=env,stdout=subprocess.PIPE,check=True)
            assert r.stdout.replace(b'\r\n',b'\n')==(ROOT/'results'/(name+'.log')).read_bytes(),name
            if name=='cases116':
                for f in ('assignments.tsv','rays.tsv','cones.tsv'):
                    assert (Path(td)/f).read_bytes()==(ROOT/'results'/f).read_bytes(),f
                print('All 4588 assignments, 431 rays and 1161 incidence records match.',flush=True)
            print(name,'matched',flush=True)
    print('All',len(jobs),'logs agree.')
if __name__=='__main__':main()
