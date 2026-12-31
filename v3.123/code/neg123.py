"""Targeted mutations on a disposable tree. Usage: python3 -B code/neg123.py"""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copytree
import json
from replay import ROOT,invoke,check

def main():
    with TemporaryDirectory() as tmp:
        root=Path(tmp)/'copy'
        copytree(ROOT,root)
        tested=[]
        def trial(file,task,change,label,why=b'AssertionError'):
            path=root/file
            old=path.read_bytes()
            new=change(old.decode('utf8')).encode('utf8')
            assert old!=new
            try:
                path.write_bytes(new)
                code,out,err=invoke(task,root)
                assert code==1 and why in err,(task,code,err[-350:])
                tested.append(task)
                print('Rejected',len(tested),task,label,flush=True)
            finally:path.write_bytes(old)
        def sub(file,task,a,b,label,why=b'AssertionError'):
            trial(file,task,lambda s:s.replace(a,b,1),label,why)
        def js(name,task,func,label):
            def revise(s):
                rows=json.loads(s)
                func(rows)
                assert rows!=json.loads(s)
                return json.dumps(rows)
            trial('data/'+name+'.json',task,revise,label)
        def change(rows):
            p=rows[0][-1][0]
            p[1]+=1
        def invert(rows):
            p=rows[0][-1][0]
            p[1]=-p[1]
        def duplicate(rows):
            rows[0][-1][1][0]=rows[0][-1][0][0]
        for name,task,other in [('ratio123','ratio123','recheck123'),('shared123','shared123','recheck123'),
                                ('ptolemy123','ptolemy123','recheck123'),('pairs123','pairs123','confirm123')]:
            for f in [change,invert,duplicate]:js(name,task,f,name+' '+f.__name__)
            js(name,other,change,name+' weight')
        for name,task in [('two450','census123'),('two200','ratio123'),('two151','shared123'),
                          ('two108','ptolemy123'),('remaining123','pairs123'),('remaining122','real123')]:
            js(name,task,lambda rows:rows.pop(),name+' omission')
        sub('code/real123.py','real123','"AJLMO"','"AJLMN"','invisible product')
        sub('code/real123.py','real123',"diff('UT','HHJ')","diff('UT','HJ')",'root exponent')
        sub('code/real123.py','real123',"diff('IJW','ABHHK')","diff('IJW','ABHK')",'pole sum')
        sub('code/affine123.py','affine123','[ 1,1,-2','[ 2,1,-2','affine point')
        sub('code/affine123.py','affine123','15,19,22','15,18,22','local dimension')
        sub('code/jets123.py','jets123','-981','-980','arc coefficient')
        sub('code/jets123.py','jets123','8,18,29,40','8,18,29,41','rank')
        sub('code/count123.py','count123','518564029','518564030','composite modulus')
        sub('code/count123.py','count123','18295122','18295121','height')
        sub('code/endpoints123.py','endpoints123','s*s-s-1','s*s-s+1','exceptional quadratic')
        sub('PROOF_ja.md','documents',r'\tag{46}',r'\tag{45}','equation number')
        sub('ZENODO.md','documents','25530280','25530281','identifier')
        sub('data/orbits.tsv','sources123','AGkbllM','AGkbLlM','source')
        sub('results/pdf_check.json','pdf_check','"rgb200": "','"rgb200": "0','200 dpi checksum',b'Distribution or log mismatch')
        tex=root/'paper.tex'
        original=tex.read_bytes()
        try:
            tex.write_bytes(original.replace(b' n(n+1)=48',b'(n+1)(n+2)=48'))
            assert tex.read_bytes()!=original
            sub('PROOF_ja.md','documents',' n(n+1)=48','(n+1)(n+2)=48','same wrong insertion count in both proofs')
        finally:
            tex.write_bytes(original)
        assert len(tested)==37
        for task in sorted(set(tested)):
            check(task,root)
            print('Restored',task,flush=True)
        print('Mutation tests',len(tested),'restored checks',len(set(tested)))
if __name__=='__main__':main()
