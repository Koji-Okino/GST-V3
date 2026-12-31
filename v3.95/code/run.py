"""Run the finite checks sequentially and compare their output with the archive."""
import limit
from pathlib import Path
from subprocess import run
import sys

root=Path(__file__).resolve().parents[1]
names=('symbolic','enhanced','second','logs','logsecond','catalogue','negative','lognegative')
for name in names:
    params=['data/survivors.txt','data/enhanced.jsonl'] if name in ('enhanced','second') else []
    cmd=[sys.executable,'-B','code/'+name+'.py',*params]
    proc=run(cmd,cwd=root,capture_output=True,check=False)
    if proc.returncode:
        print(proc.stderr.decode('utf-8',errors='replace'))
        raise SystemExit('Failed: '+name)
    assert proc.stdout.splitlines()==(root/'results'/(name+'.log')).read_bytes().splitlines(),name
    print(name+'.log matches.')
print('All eight checks passed. See the manuscript for the mathematical arguments.')
