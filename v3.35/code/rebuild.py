"""Build and compare the separate C++ palette/assignment enumeration."""
from pathlib import Path
import subprocess,tempfile
from criterion import LIMIT
ROOT=Path(__file__).resolve().parents[1]
def independent(data):
    with tempfile.TemporaryDirectory(prefix='gst335_') as directory:
        d=Path(directory);exe=d/'verify335'
        subprocess.run(['g++','-O2','-std=c++17',str(ROOT/'code/independent.cpp'),'-o',str(exe)],check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        log=subprocess.check_output([str(exe),str(ROOT/'data/posets.txt'),str(d/'results')],text=True)
        for name in ('local_options.csv','scenarios.csv','low_cost_counts.bin'):
            assert (d/'results'/name).read_bytes()==data['results/'+name],name
        return log.encode()
