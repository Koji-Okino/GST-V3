"""Run sequentially and compare archived logs. No writes to the distribution."""
import limit
from pathlib import Path
import sys,subprocess,os
ROOT=Path(__file__).resolve().parents[1]
tasks='sources120 matrix120 directions120 doubleorigin120 scale119 rows120 curves120 points120 count120 four120 reciprocal120 documents pdf_check'.split()
def invoke(task,folder=ROOT,extra=()):
    p=subprocess.run([sys.executable,'-B',str(folder/'code'/(task+'.py')),*extra],cwd=folder,
           env={**os.environ,'PYTHONUTF8':'1','PYTHONDONTWRITEBYTECODE':'1','OPENBLAS_NUM_THREADS':'1'},
           stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    return p.returncode,p.stdout.replace(b'\r\n',b'\n'),p.stderr
def check(task,folder=ROOT,extra=()):
    code,out,err=invoke(task,folder,extra)
    if code:sys.stderr.buffer.write(err)
    assert code==0,(task,code)
    assert out==(folder/'results'/(task+'.log')).read_bytes().replace(b'\r\n',b'\n'),task
if __name__=='__main__':
    assert len(sys.argv)<=2
    for task in tasks:
        ext=[str(Path(sys.argv[1]).resolve())] if task=='sources120' and len(sys.argv)==2 else []
        check(task,extra=ext)
        print(task,'OK',flush=True)
    print('All',len(tasks),'logs agree.')
