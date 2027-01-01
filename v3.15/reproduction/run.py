"""Measure the checks in a working copy. Logs in reproduction/ are overwritten."""
import sys,resource,os,subprocess,platform,time
from pathlib import Path
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from instance import ROOT,sha,dump
if not __debug__:raise RuntimeError('Enable assertions')
def monitor():
    targets=[ROOT/'SOURCES.csv',*ROOT.glob('*.py')]
    for sub in ('previous','proofs','data'):
        targets+=list((ROOT/sub).rglob('*'))
    return {p.relative_to(ROOT).as_posix():sha(p.read_bytes()) for p in sorted(targets)
            if p.is_file() and '__pycache__' not in p.parts}

def main():
    import numpy
    initial=monitor()
    (here/'inputs.json').write_bytes(dump(initial))
    env=dict(python=platform.python_version(),platform=sys.platform,numpy=numpy.__version__,
             limit_bytes=27_500_000_000,monitored=len(initial),
             rss='Per command, Linux wait4 ru_maxrss times 1024. No sum across processes.')
    (here/'environment.json').write_bytes(dump(env))
    runs=[]
    for name in ('previous','lists','proofs','profiles','reuse','graphs'):
        script='verify_'+name+'.py'
        t=time.monotonic()
        with (here/(script+'.log')).open('wb') as log:
            proc=subprocess.Popen([sys.executable,'-B',script],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
            _,exitstatus,usage=os.wait4(proc.pid,0)
            proc.returncode=os.waitstatus_to_exitcode(exitstatus)
        row=dict(script=script,seconds=round(time.monotonic()-t,3),exit=proc.returncode,
                 peak_rss_bytes=usage.ru_maxrss*1024,unchanged=initial==monitor())
        runs.append(row)
        (here/'run_summary.json').write_bytes(dump(runs))
        print(row,flush=True)
        assert proc.returncode==0 and row['unchanged']
    print('PASS',len(runs),'checks,',len(initial),'files unchanged')
if __name__=='__main__':main()
