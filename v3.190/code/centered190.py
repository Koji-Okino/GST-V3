"""Reconstruct the determinants and check all assignments in centered coordinates."""
from pathlib import Path
import os, subprocess, sys, tempfile
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import limit
from audit_minors import generate

def run():
    data=(here.parent/'results/fifth190.tsv').read_bytes()
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)
        exe=path/'center'
        template=path/'template.txt'
        generate(template)
        command=[os.environ.get('CXX','g++'),'-std=c++17','-O3']
        if hasattr(os,'uname') and os.uname().machine in ('x86_64','amd64') and not os.environ.get('GENERIC190'):
            command+=['-march=native']
        if not os.environ.get('SERIAL190'):
            command+=['-fopenmp']
        subprocess.run(command+[str(here/'center.cpp'),'-o',str(exe)],check=True)
        env=dict(os.environ,OMP_NUM_THREADS='4',OMP_STACKSIZE='4M',MALLOC_ARENA_MAX='2')
        print('Centered recurrence modulo 65537')
        lines=[]
        for mode in (str(template),'D'):
            lines.extend(subprocess.check_output([str(exe),mode],input=data,env=env).decode('ascii').splitlines())
        assert lines==['H17 14487 full column rank','H20 2444 full column rank',
                       'S14 597 rank 336','D 346 rank 5'],lines
        print(*lines,sep='\n')
        print('Confirmed 17874 assignments')

if __name__=='__main__':
    run()
