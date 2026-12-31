"""Small counterfactual checks in isolated temporary directories. No file in the package changes."""
from pathlib import Path
import resource
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError('Enable assertions')
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (soft,hard,27_500_000_000) if x>=0),hard))
ROOT=Path(__file__).resolve().parents[1]

def invoke(dest,program):
    return subprocess.run([sys.executable,'-B',str(dest/'code'/(program+'.py'))],
                          cwd=dest,capture_output=True,text=True)

trials=[
('input', 'verify', ['data/survivors.txt'], 'Abjcgfkdh','AbjcgfkdH'),
('selection','four',['code/four.py'],'if values[0]!=values[1]','if values[0]==values[1]'),
('cut direction','crosscheck',['code/winding.py'],'delta += 2*p*j','delta -= 2*p*j'),
('endpoint sign','crosscheck',['code/winding.py'],'see(y,-y) if z[0]','see(-y,y) if z[0]'),
('unmarked degrees','crosscheck',['code/winding.py'],'sum(x//4 for x in room)','sum(x//2 for x in room)'),
('event data','crosscheck',['results/events.txt'],'2875 aPbTQ 2 4 3','2875 aPbTQ 2 3 4'),
('word list','independent',['results/survivors.txt'],'AFnlGkClHnB','AFnlGkClHnb'),
('coverage','coverage',['results/coverage.txt'],'2345/2534/aaTPTT','2345/2534/aaPTTT'),
('parallel formulas','documents',['paper.tex','PROOF_ja.md'],'(N_R,N_L)=(5,2)','(N_R,N_L)=(4,3)')]
with TemporaryDirectory() as tmp:
    dest=Path(tmp)/'check'
    shutil.copytree(ROOT,dest)
    baseline=sorted(set(t[1] for t in trials))
    for program in baseline:
        result=invoke(dest,program)
        assert result.returncode==0,result.stderr
    print('Unmodified programs passing:',len(baseline))
    for key,program,paths,before,after in trials:
        for path in paths:
            data=(ROOT/path).read_bytes()
            assert before.encode() in data
            (dest/path).write_bytes(data.replace(before.encode(),after.encode()))
        r=invoke(dest,program)
        assert r.returncode!=0 and ('AssertionError' in r.stderr or 'ValueError' in r.stderr), (key,r.stderr)
        print('Detected:',key)
        for path in paths:
            shutil.copyfile(ROOT/path,dest/path)
    print('All',len(trials),'changes detected.')
