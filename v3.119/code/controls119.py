"""Negative tests in a temporary copy, followed by positive replays."""
import limit,shutil,tempfile
from pathlib import Path
from replay import ROOT,invoke,check,tasks
def main():
    import json
    digest=json.loads((ROOT/'results/pdf_check.json').read_text(encoding='utf-8'))['distributed']['sha256']
    broken=('1' if digest[0]=='0' else '0')+digest[1:]
    cases=[
    ('sources119','code/degree112.py','13','14'),
    ('model119','data/model_cover.json','"var","c"','"var","z"'),
    ('model119','data/model_d.json','"var","r"','"var","h"'),
    ('model119','data/model_g.json','"var","h"','"var","r"'),
    ('check119','code/model119.py','8*d*k/5','7*d*k/5'),
    ('check119','code/model119.py','-sum(H)*q','sum(H)*q'),
    ('scale119','data/scale.tsv','-10000000','-10000001'),
    ('geometry119','code/res119.py','5+7*x','5+8*x'),
    ('res119','code/res119.py','assert counts==[2,2,3,16,16]','assert counts==[2,2,3,16,15]'),
    ('count119','code/count119.py','2+2+3+16+16','2+2+3+16+15'),
    ('count119','code/count119.py','M+M**3','M+2*M**3'),
    ('double119','data/cert.json','[0, 0, 0, 0, 2','[-1, 0, 0, 0, 2'),
    ('double119','data/cert.json','"AoGNkbllM"','"AoGNkBllM"'),
    ('double119','data/survivors.txt','AGkbllM','AGkbLlM'),
    ('double119','data/orbits.tsv','1,3,14,42','1,3,14,41'),
    ('example119','code/example119.py','[-1,1,1,-1]','[1,1,1,-1]'),
    ('documents','PROOF_ja.md','46\\,854','46\\,855'),
    ('documents','paper.tex','tag{32}','tag{33}'),
    ('documents','ZENODO.md','25507250','25507251'),
    ('pdf_check','results/pdf_check.json',digest,broken),
    ('pdf_check','results/tex_build_A.log','Pass 2 exit: 0','Pass 2 exit: 1'),
    ('double119','code/double119.py','for i,j in gaps:', 'for i,j in reversed(gaps):'),
    ('geometry119','code/geometry119.py','coeff(RJ,5),coeff(RH,5)','coeff(RH,5),coeff(RJ,5)'),
    ('check119','code/model119.py','delta2=delta2,h2=h2','delta2=-delta2,h2=h2')]
    with tempfile.TemporaryDirectory() as temp:
        path=Path(temp)/'copy'
        shutil.copytree(ROOT,path)
        for t,f,old,new in cases:
            p=path/f
            orig=p.read_bytes()
            assert old.encode() in orig,(t,old)
            try:
                p.write_bytes(orig.replace(old.encode(),new.encode(),1))
                status,out,err=invoke(t,path)
                assert status!=0,(t,f)
                assert b'AssertionError' in err or (t=='pdf_check' and
                   (b'Distribution or log mismatch' in err or b'Unsuccessful TeX pass' in err)),(t,f,err[-250:])
            finally:
                p.write_bytes(orig)
            print('rejected',t,f,flush=True)
        for t in tasks:
            check(t,path)
            print('restored',t,flush=True)
        print(len(cases),'negative controls and',len(tasks),'restored checks passed.')
if __name__=='__main__':main()
