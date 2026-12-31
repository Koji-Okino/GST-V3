"""Compile and compare the separate direct-assignment implementation."""
from pathlib import Path
import subprocess,tempfile
from criterion import LIMIT

ROOT=Path(__file__).resolve().parents[1]


def independent(expected):
    with tempfile.TemporaryDirectory(prefix='gst334_rebuild_') as directory:
        d=Path(directory);exe=d/'independent';counts=d/'counts.csv';coeff=d/'coeff.csv';local=d/'local.csv'
        subprocess.run(['g++','-O2','-std=c++17',str(ROOT/'code/independent.cpp'),'-o',str(exe)],check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        log=subprocess.check_output([str(exe),str(counts),str(coeff),str(local)],text=True)
        for name,path in [('results/counts.csv',counts),('results/coefficients.csv',coeff),('results/local_contributions.csv',local)]:
            assert path.read_bytes()==expected[name],name
        return log.encode()

