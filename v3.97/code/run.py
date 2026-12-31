"""Recompute the thirteen mathematical logs from the archive."""
import limit
from pathlib import Path
import subprocess
import sys
root = Path(__file__).resolve().parents[1]
for name in ('identities','support','centers','projection','check_alt','symmetry','symmetry_alt','point','reconstruct',
             'residual','second','catalogue','weight_tests'):
    proc = subprocess.run([sys.executable,'-B','code/'+name+'.py'],
                          cwd=root,stdout=subprocess.PIPE,check=True)
    assert proc.stdout.splitlines()==(root/'results'/(name+'.log')).read_bytes().splitlines(),name
    print(name+'.log matches.',flush=True)
print('All thirteen logs match. See the paper for the mathematical arguments.')
