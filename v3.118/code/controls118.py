"""Run negative controls on private temporary copies. Never write to distribution files."""
import limit
from pathlib import Path
import os,shutil,subprocess,sys,tempfile

ROOT=Path(__file__).resolve().parents[1]
tests=[
 ('support118','code/contacts.py',"planes = ('ABFGJO'","planes = ('ABFGJ'","full product mask"),
 ('support118','code/support118.py','==45','==44','independent planes'),
 ('support118','code/support118.py',"('G','F','BNO',548)","('G','F','BN',548)",'support implication'),
 ('support118','code/support118.py',"'NO':(58","'NO':(59",'first pruning count'),
 ('support118','code/support118.py',"'AB':(8","'AB':(7",'last nonempty stage'),
 ('support118','results/common116.tsv','1\t1\t1\t1\t-\t','1\t2\t1\t1\t-\t','row index'),
 ('index117','code/index117.py','==[5,5]','==[4,6]','contacts in Section 5 of the input'),
 ('pole117','code/pole117.py','4*r**2*y-6*r**2','4*r**2*y-5*r**2','resultant input'),
 ('nine117','code/nine117.py','-5*alpha*rho+2*rho**2','-5*alpha*rho+3*rho**2','cubic obstruction'),
 ('last117','code/last117.py','rem(p,g,i)==-4*i-1','rem(p,g,i)==-4*i+1','final remainder'),
 ('reflection118','code/reflection118.py','p:-r','p:r','reflected endpoint'),
 ('reflection118','code/reflection118.py','W.subs(t,0)*y**2-a*a*X','W.subs(t,0)*y**2+a*a*X','fixed-locus identity'),
 ('reflection118','code/reflection118.py','return rows, [Q,y]','return rows, [Q,y+1]','false linear consequence'),
 ('arithmetic118','code/arithmetic118.py','-12-4-16','-12-4-15','degree subtraction'),
 ('arithmetic118','code/arithmetic118.py','y[0]+y[1]','y[0]-y[1]','odd coordinate'),
 ('arithmetic118','code/arithmetic118.py','(t-5)','(t+5)','trace signature'),
 ('splits118','code/splits118.py',"A*F-J*L,Csum","A*F+J*L,Csum","endpoint sign"),
 ('splits118','code/splits118.py',"H*I+G*B*F","H*I-G*B*F","split N"),
 ('graph118','code/graph118.py',"p*ev(U3,1)+I1*Tp","p*ev(U3,1)-I1*Tp","second graph section"),
 ('graph118','code/graph118.py',"v-u-Y,2*e","v-u+Y,2*e","elimination of Y"),
 ('obstruction118','code/obstruction118.py',"Msmall.det()==2","Msmall.det()==-2","second-order determinant"),
 ('obstruction118','code/obstruction118.py',"eq6.append(inv*l-1)","eq6.append(inv*l)","missing unit in the last branch"),
 ('documents','PROOF_ja.md',r'\tag{36}',r'\tag{37}','Japanese equation number'),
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
        print('All',len(tests),'corruptions rejected and all clean job logs reproduced.')

if __name__=='__main__':
    main()
