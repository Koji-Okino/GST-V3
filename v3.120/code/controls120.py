"""Negative tests in a temporary copy, followed by positive replays."""
import limit,shutil,tempfile
from pathlib import Path
from replay import ROOT,invoke,check,tasks
def main():
    import json
    digest=json.loads((ROOT/'results/pdf_check.json').read_text(encoding='utf-8'))['distributed']['sha256']
    broken=('1' if digest[0]=='0' else '0')+digest[1:]
    cases=[
    ('sources120','code/degree112.py','13','14'),
    ('sources120','data/scale.tsv','-10000000','-10000001'),
    ('sources120','data/orbits.tsv','1,3,14,42','1,3,14,41'),
    ('sources120','data/survivors.txt','AGkbllM','AGkbLlM'),
    ('matrix120','code/matrix120.py','-2*A*B*t*o','+2*A*B*t*o'),
    ('matrix120','code/matrix120.py','[2*(r*u*x+1-r*v*q)','[2*(r*u*x+1+r*v*q)'),
    ('matrix120','code/matrix120.py','%101==89','%101==90'),
    ('directions120','code/directions120.py','-4*p*q**3','-5*p*q**3'),
    ('doubleorigin120','code/doubleorigin120.py','(0,4,12)','(0,4,13)'),
    ('doubleorigin120','code/doubleorigin120.py','U==R.zero and V==R.one','U==R.one and V==R.zero'),
    ('doubleorigin120','code/doubleorigin120.py','return out[1:],rr[1:]','return out,rr'),
    ('scale119','data/scale.tsv','-10000000','-10000001'),
    ('rows120','code/rows120.py','coeff(RJ,5),coeff(RH,5)','coeff(RH,5),coeff(RJ,5)'),
    ('curves120','code/curves120.py','15+22*t+3*l','15+23*t+3*l'),
    ('points120','code/points120.py','assert H.degree()==28','assert H.degree()==27'),
    ('count120','code/count120.py','2*(28+28)','2*(28+27)'),
    ('count120','code/count120.py','23256','23255'),
    ('four120','data/cert.json','[0, 0, 0, 0, 2','[-1, 0, 0, 0, 2'),
    ('four120','data/oneaxis.json','[0,0,0,0,2','[-1,0,0,0,2'),
    ('four120','data/twoaxis.json','[26,462]','[26,463]'),
    ('reciprocal120','data/twoaxis.json','[26,462]','[26,463]'),
    ('reciprocal120','data/twoaxis.json','[26,462]','[26,-462]'),
    ('documents','PROOF_ja.md','46\\,262','46\\,263'),
    ('documents','paper.tex','tag{32}','tag{33}'),
    ('documents','ZENODO.md','25507327','25507328'),
    ('pdf_check','results/pdf_check.json',digest,broken),
    ('pdf_check','results/tex_build_A.log','Pass 2 exit: 0','Pass 2 exit: 1')]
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
