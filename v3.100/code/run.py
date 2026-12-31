"""Replay all mathematical checks. No files in the archive are modified."""
import limit
from pathlib import Path
import subprocess
import sys
root = Path(__file__).resolve().parents[1]
checks = ('catalogue','fixed_marks','dzero','model','identities','projections','compress','row_lift')
for name in checks:
    proc = subprocess.run([sys.executable,'-B','code/'+name+'.py'],
                          cwd=root,stdout=subprocess.PIPE,check=True)
    assert proc.stdout.splitlines()==(root/'results'/(name+'.log')).read_bytes().splitlines(),name
    print(name+'.log matches.',flush=True)
print('All eight mathematical logs match. See the paper for the proofs.')
