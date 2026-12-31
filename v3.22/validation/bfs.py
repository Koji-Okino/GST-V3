"""Optional second census from contextual edges and all-source BFS."""
import sys, subprocess, hashlib, tempfile
from pathlib import Path
import os
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'parent/code'))
import metric as m
ps=m.paths(571,443)
fixed,options=m.pieces((571,443))
data=[' '.join(str(len(p)-1) for p in ps)]
def put(edge_list):
    data.append(str(len(edge_list)))
    data.extend('%d %d'%pair for pair in edge_list)
put(fixed)
for row in sorted(options):
    data.append(str(len(options[row])))
    for edges in options[row]:put(edges)
with tempfile.TemporaryDirectory() as tmp:
    exe=str(Path(tmp)/'bfs')
    subprocess.run([os.getenv('CXX','g++'),'-std=c++17','-O3',str(root/'validation/bfs.cpp'),'-o',exe],check=True)
    out=subprocess.check_output([exe],input=('\n'.join(data)+'\n').encode())
assert out==(root/'data/scan.txt').read_bytes()
print('PASS all-source BFS, 16384 graphs x 388 starts, all 8 columns match')
print('SHA-256',hashlib.sha256(out).hexdigest())
