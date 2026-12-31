"""Rebuild the row masks and first determinant column of cert8.tsv."""
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import os,subprocess

here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
source=run_path(str(here/'screen8.py'))

def verify(other=False,same=False):
    assert not same or other
    prime=998244353 if other and not same else 1000000007
    assert all(prime%i for i in range(2,isqrt(prime)+1))
    name='other8' if other else 'rank8'
    with TemporaryDirectory() as folder:
        root=Path(folder)
        exe=root/(name+'.exe' if os.name=='nt' else name)
        program=here/(name+'.cpp')
        flags=['-DGST_COMPARE_ENTRIES'] if same else []
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',*flags,
                        str(program),'-o',str(exe)],check=True)
        with source['cert'].open('rb') as file, (root/'input').open('wb') as inp:
            assert next(file)==source['header']
            for line in file:
                inp.write(b'\t'.join(line.split(b'\t')[:8 if other else 7])+b'\n')
        with (root/'input').open('rb') as inp, (root/'out').open('wb') as out:
            subprocess.run([str(exe)],stdin=inp,stdout=out,check=True)
        count=total=0
        digest=sha256()
        with (root/'out').open('rb') as out:
            for raw,row in zip(out,source['rows'](),strict=True):
                answer=tuple(map(int,raw.split()))
                assert answer==(row[8:9] if same else row[-1:] if other else row[:9]),row
                assert 0<answer[-1]<prime
                total=(total+answer[-1])%prime
                digest.update(str(answer[-1]).encode()+b'\n')
                count+=1
        assert count==481371
        print("Prime",prime,"verified",count,"nonzero minors of order 15")
        print("Sum modulo prime",total)
        print("SHA256 of determinant column with LF",digest.hexdigest())
        if same:
            print("Matched all",count*17*15,"entries before elimination, all masks and signed minors.")

if __name__=='__main__':
    verify()
