"""Negative controls on isolated copies. Do not modify archive members."""
import limit
from pathlib import Path
import os, shutil, sys, subprocess
from tempfile import TemporaryDirectory
root=Path(__file__).resolve().parents[1]
tests=[
 ('code/scale115.py','O=-b*','O=b*','scale115'),
 ('code/scale115.py','H-U*s*J','H+U*s*J','scale115'),
 ('code/scale115.py','H*I+U*s*F','H*I-U*s*F','scale115'),
 ('code/plane115.py','-u-3*v','-u-2*v','plane115'),
 ('code/plane115.py','-82944','-82945','plane115'),
 ('code/plane115.py','Rational(2,3)','Rational(3,2)','plane115'),
 ('results/assignments.tsv','FHIJLQZPS','F2HIJLQZPS','audit115'),
 ('results/assignments.tsv','6/2,6','6/2,7','audit115'),
 ('paper.tex','hi+uf=-u^2/2','hi+uf=u^2/2','documents'),
 ('PROOF_ja.md','12+6+40+0+1','12+6+40+1+0','documents'),
 ('ZENODO.md','25476455','25476454','documents'),
 ('code/derivative115.py','(-2,3,4,-7)','(2,3,4,-7)','derivative115'),
 ('code/derivative115.py','if not smaller:', 'if not smaller and not vanishes:', 'derivative115'),
 ('code/plane115.py','9216*Y**2*(X-Y)','9216*Y**2*(Y-X)','plane115'),
 ('code/plane115.py','== -63','== -62','plane115'),
 ('paper.tex','2L_I=L_N+L_Z','2L_I=L_N-L_Z','documents'),
 ('PROOF_ja.md','216Y^2(X-Y)','216Y^2(Y-X)','documents')]
def run():
    env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    with TemporaryDirectory() as tmp:
        base=Path(tmp)
        for name in ['code','results']:
            shutil.copytree(root/name,base/name)
        for name in ['paper.tex','PROOF_ja.md','ZENODO.md']:
            shutil.copyfile(root/name,base/name)
        def check(job):
            return subprocess.run([sys.executable,'-B',str(base/'code'/(job+'.py'))],
                                  capture_output=True,cwd=base,env=env)
        for k,(file,a,b,job) in enumerate(tests,1):
            p=base/file
            src=p.read_bytes()
            assert a.encode() in src
            p.write_bytes(src.replace(a.encode(),b.encode(),1))
            r=check(job)
            assert r.returncode!=0 and b'AssertionError' in r.stderr,(k,r.stderr)
            p.write_bytes(src)
            print(k,job,'detected')
        for job in sorted({t[-1] for t in tests}):
            assert check(job).returncode==0
        print(len(tests),'altered copies rejected and',len({t[-1] for t in tests}),'restored programs passed.')
if __name__=='__main__':run()
