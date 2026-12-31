"""Compile and run the separate palette, capacity and full min-plus program."""
from pathlib import Path
import subprocess,tempfile
from criterion import LIMIT
ROOT=Path(__file__).resolve().parents[1]
def independent(data):
    with tempfile.TemporaryDirectory(prefix='gst336_') as directory:
        d=Path(directory);exe=d/'verify336'
        subprocess.run(['g++','-O2','-std=c++17',str(ROOT/'code/independent.cpp'),'-o',str(exe)],check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        log=subprocess.check_output([str(exe),str(ROOT/'data/posets.txt'),str(d/'results')],text=True)
        for name in ('local_options.csv','special_scenarios.csv','classification.csv'):
            assert (d/'results'/name).read_bytes()==data['results/'+name],name
        return log.encode(),(d/'results/dp_stages.csv').read_bytes()
