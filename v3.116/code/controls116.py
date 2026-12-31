"""Temporary changes only. Check that the verifiers reject each altered item."""
import limit
from pathlib import Path
import shutil,sys,subprocess
from tempfile import TemporaryDirectory
root=Path(__file__).resolve().parents[1]
tests=[
 ('documents','PROOF_ja.md','2026\u5e7412\u670823\u65e5','2026\u5e7412\u670824\u65e5'),
 ('documents','paper.tex','all five have a pole','all six have a pole'),
 ('section4_check','results/assignments.tsv','planeG','planeK'),
 ('weight116','code/weight116.py','-196, 2187','-197, 2187'),
 ('common116','results/common116.tsv','orbit_size','orbit_sizes'),
 ('documents','PROOF_ja.md','16\\,152','16\\,153'),
 ('documents','ZENODO.md','25492388','25492389'),
 ('audit116','results/assignments.tsv','ABILNOSWV','A2BILNOSWV'),
 ('audit116','results/rays.tsv','0\t0\t0\t0\t0\t0\t0\t0\t0','-1\t0\t0\t0\t0\t0\t0\t0\t0'),
 ('audit116','code/heights116.py',"'A',1,3,1","'A',1,4,1"),
 ('balance116','code/balance116.py','[54,55,56','[55,55,56'),
 ('algebra116','code/algebra116.py','==5*al/2','==6*al/2'),
 ('residual116','code/residual116.py','334080+155520','334081+155520'),
 ('residual116','code/residual116.py','total += 3-2','total += 3-1'),
 ('pdf_check','results/tex_build_A.log','Pass 2 exit: 0','Pass 2 exit: 1')]
with TemporaryDirectory() as work:
    d=Path(work)/'copy'
    shutil.copytree(root,d)
    def run(code):
        p=subprocess.run([sys.executable,'-B',str(d/'code'/(code+'.py'))],
                         cwd=d,capture_output=True)
        return p.returncode,p.stderr
    for code,name,a,b in tests:
        path=d/name
        src=path.read_bytes()
        temp=src.replace(a.encode(),b.encode(),1)
        assert temp!=src
        path.write_bytes(temp)
        rc,err=run(code)
        path.write_bytes(src)
        assert rc and (b'AssertionError' in err or b'Unsuccessful TeX pass' in err),(name,err)
        print('Rejected',code,name,flush=True)
    for code in sorted(set(z[0] for z in tests)):
        assert run(code)[0]==0,code
        print('Restored',code,flush=True)
