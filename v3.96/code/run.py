"""Recompute seven logs from the archive. Use an unoptimized Python."""
import limit
from pathlib import Path
import subprocess
import sys

root=Path(__file__).resolve().parents[1]
for name in ('symbolic','reconstruct','example','residual','second','catalogue','weight_tests'):
    command=['code/reconstruct.py','-1','-3','3','1','1'] if name=='example' else ['code/'+name+'.py']
    proc=subprocess.run([sys.executable,'-B',*command],cwd=root,stdout=subprocess.PIPE,check=True)
    assert proc.stdout.splitlines()==(root/'results'/(name+'.log')).read_bytes().splitlines(),name
    print(name+'.log matches.')
print('All seven logs match. See the paper for the mathematical arguments.')
