"""Check the same complementary matrices via the shifted recurrence [5, (5)]."""
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import os
import subprocess

here=Path(__file__).resolve().parent
run_path(str(here/"limit.py"))
src=(here.parent/"results"/"moments193.log").read_text("ascii").splitlines()
targets=[]
for line in src[2:-1]:
    e,m,q,i,j,r,k,nrows,rank,*_=map(int,line.split())
    assert k==(i+1)*(j+1) and rank==7 and r==i*e+j*m==e*m-e-m-q
    targets.append((e,m,q,i,j,r,6,nrows,7,rank))
assert len(targets)==len(set(targets))==554
data=''.join(' '.join(map(str,t))+'\n' for t in targets)
with TemporaryDirectory() as tmp:
    exe=Path(tmp)/("shift.exe" if os.name=="nt" else "shift")
    subprocess.run([os.environ.get("CXX","g++"),"-std=c++17","-O3",
                    str(here/"shifted193.cpp"),"-o",str(exe)],check=True)
    out=subprocess.check_output([str(exe)],input=data.encode('ascii'))
    print(out.decode('ascii').strip())
