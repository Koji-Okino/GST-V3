"""Run negative controls on private temporary copies. Never write to distribution files."""
import limit
from pathlib import Path
import os,shutil,subprocess,sys,tempfile

ROOT=Path(__file__).resolve().parents[1]
tests=[
 ('common116','results/common116.tsv','1\t1\t1\t1\t-\t','1\t1\t1\t1\t1\t','orbit index'),
 ('index117','code/index117.py','2*u-l-x[','u-l-x[','strict order bound'),
 ('index117','code/index117.py','AFHIJLNZPSW\',\'Q\'','AFHIJLNZPSW\',\'-\'','untracked multiplicity'),
 ('pole117','code/pole117.py','4*r**2*y-6*r**2','4*r**2*y-5*r**2','resultant input'),
 ('normalize117','code/nine117.py','2*HH*T+u*A*B*t*OO','2*HH*T-u*A*B*t*OO','normalized sign'),
 ('nine117','code/nine117.py','M.rank()==23','M.rank()==22','Jacobian rank'),
 ('nine117','code/nine117.py','-5*alpha*rho+2*rho**2','-5*alpha*rho+3*rho**2','cubic obstruction'),
 ('last117','code/last117.py','rem(p,g,i)==-4*i-1','rem(p,g,i)==-4*i+1','final remainder'),
 ('degree117','code/four117.py','11881728000','11881728001','four-plane leading coefficient'),
 ('degree117','code/sigma117.py','e.LC()==-47916','e.LC()==-47915','quadric leading coefficient'),
 ('documents','PROOF_ja.md','\u78ba\u5b9a\u7248','\u521d\u7a3f','Japanese status'),
 ('index117','code/index117.py','==[5,5]','==[4,6]','contact counts'),
 ('documents','paper.tex','x_H=d+u-e<d','x_H=u','order substitution'),
 ('documents','PROOF_ja.md','S(bs)/b^2','S(bs)/b','residual scaling'),
 ('index117','code/index117.py',"k['H']+k['I']-k['L']","k['H']+k['I']+k['L']",'second endpoint'),
 ('last117','code/last117.py','resultant(P,Q,i)==15552','resultant(P,Q,i)==15553','alternative resultant'),
 ('documents','ZENODO.md','2026-12-23','2026-12-22','registration date')]
def main():
    with tempfile.TemporaryDirectory() as scratch:
        root=Path(scratch)/'case'
        shutil.copytree(ROOT,root)
        env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
        def run(job):
            return subprocess.run([sys.executable,'-B',str(root/'code'/(job+'.py'))],
                                  cwd=root,env=env,capture_output=True)
        for job,name,old,new,label in tests:
            path=root/name
            before=path.read_bytes()
            assert old.encode() in before,label
            path.write_bytes(before.replace(old.encode(),new.encode(),1))
            r=run(job)
            assert r.returncode!=0 and b'AssertionError' in r.stderr,(label,r.stderr)
            path.write_bytes(before)
            print('Rejected:',label,flush=True)
        for job in sorted({t[0] for t in tests}):
            r=run(job)
            assert r.returncode==0 and r.stdout.replace(b'\r\n',b'\n')==(ROOT/'results'/(job+'.log')).read_bytes(),(job,r.stderr)
            print('Restored:',job,flush=True)
        print('All',len(tests),'corruptions rejected and all 8 clean logs reproduced.')

if __name__=='__main__':
    main()
