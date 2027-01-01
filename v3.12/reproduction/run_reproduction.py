"""Run the four default verification commands with per-child Linux measurements."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import hashlib,json,os,platform,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'reproduction'

def inputs():
 paths=list(ROOT.glob('*.json'))+list(ROOT.glob('*.csv'))+list(ROOT.glob('*.py'))
 paths += [ROOT/n for n in ('mandatory_table.tex','additional_table.tex','compatible_table.tex','metrics.tex')]
 for folder in ('upstream','evidence','proofs'):paths+=list((ROOT/folder).rglob('*'))
 return {p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(paths)) if p.is_file()}

def main():
 if not __debug__:raise RuntimeError('Assertions must be enabled')
 if sys.platform!='linux':raise RuntimeError('Measurements require Linux/WSL')
 import numpy
 env=dict(python=platform.python_version(),numpy=numpy.__version__,platform='Linux',limit_bytes=27_500_000_000,measurement='Per-child Linux wait4 ru_maxrss * 1024')
 (OUT/'environment.json').write_text(json.dumps(env,indent=2)+'\n')
 before=inputs();(OUT/'inputs_before.json').write_text(json.dumps(before,indent=2)+'\n');rows=[]
 for script in ('verify_finite.py','verify_upper.py','check_graphs.py','make_tables.py'):
  t=time.monotonic()
  with (OUT/(script+'.log')).open('wb') as log:
   p=subprocess.Popen([sys.executable,'-B',script],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
   _,status,usage=os.wait4(p.pid,0);p.returncode=os.waitstatus_to_exitcode(status)
  r=dict(script=script,exit=p.returncode,seconds=round(time.monotonic()-t,3),peak_rss_bytes=usage.ru_maxrss*1024,inputs_unchanged=inputs()==before);rows.append(r)
  (OUT/'run_summary.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(r),flush=True)
  if r['exit'] or not r['inputs_unchanged']:raise RuntimeError('Verification failed')
 print('PASS all four commands;',len(before),'input/evidence files unchanged',flush=True)
if __name__=='__main__':main()
