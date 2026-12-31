"""Reconstruct all entries twice and verify one square certificate per triple."""
import os, subprocess, sys
from tempfile import TemporaryDirectory
from collections import Counter
from pathlib import Path
from runpy import run_path
from hashlib import sha256
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
read=run_path(str(here/'screen.py'))['read']
from flint import fmpz_mat,nmod_mat
P=65537

def check(exe,h,tmp):
    d=(0,0,0,2,3,5,7,11)[h]
    R=(0,0,0,3,4,9,13,13)[h]
    file=tmp/'in'
    with file.open('wb') as f:
        for row in read(h): f.write((' '.join(map(str,row[:7]))+'\n').encode())
    matrix=tmp/'out'
    with file.open('rb') as inp, matrix.open('wb') as out:
        subprocess.run([exe,str(h-1)],stdin=inp,stdout=out,check=True)
    digest=sha256()
    count=0
    with matrix.open('rb') as f:
        for t,raw in zip(read(h),f,strict=True):
            row=list(map(int,raw.split()))
            assert tuple(row[:3])==t[:3] and len(row)==3+R*d
            assert 0<=min(row[3:])<=max(row[3:])<P
            mask,det=t[-2:]
            assert 0<mask<1<<R and mask.bit_count()==d and 0<det<P
            a=[v for j in range(R) if mask>>j&1 for v in row[3+d*j:3+d*(j+1)]]
            assert int(nmod_mat(d,d,a,P).det())==det
            assert int(fmpz_mat(d,d,a).det())%P==det
            digest.update(raw.replace(b'\r\n',b'\n'))
            count+=1
    print(h,count,count*d*R,count*d*d,digest.hexdigest(),flush=True)
    return count,count*d*R,count*d*d

def old(exe):
    old=(here.parent/'data/control194.txt').read_text(encoding='ascii').splitlines()
    assert len(old)==846 and old.pop()=='2555276 74940133'
    items=[list(map(int,x.split())) for x in old]
    inp=''.join(' '.join(map(str,t[:7]))+'\n' for t in items).encode()
    lines=subprocess.check_output([exe,'5'],input=inp).splitlines()
    for t,line in zip(items,lines,strict=True):
        a=list(map(int,line.split()))
        assert t[:3]==a[:3] and len(t)==65
        assert [v for j in t[9:16] for v in a[3+7*(j-1):3+7*j]]==t[16:]
    print('Earlier recurrence: 845 matrices / 41405 selected entries match.')

with TemporaryDirectory() as wd:
    tmp=Path(wd)
    exe=tmp/('pair.exe' if os.name=='nt' else 'pair')
    subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',
                    str(here/'pair.cpp'),'-o',str(exe)],check=True)
    old(exe)
    print('h certificates entries minor-entries SHA256 of full matrix lines')
    total=[sum(xs) for xs in zip(*(check(exe,h,tmp) for h in range(3,8)))]
    assert total[0]==215967
    print('Totals',*total)
