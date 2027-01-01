"""Check the table command's nonwriting default, opt-in repair, and memory cap."""
import json
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import tempfile

LIMIT=27_500_000_000
resource.setrlimit(resource.RLIMIT_AS,(LIMIT,LIMIT))
ROOT=Path(__file__).resolve().parents[1]
TABLES=('coverage.tex','higher_coverage.tex','metrics.tex')

def main():
    records=[]
    with tempfile.TemporaryDirectory() as tmp:
        base=Path(tmp)
        for name in ('make_tables.py','results.json')+TABLES:
            shutil.copyfile(ROOT/name,base/name)
        def run(*flags):
            return subprocess.run([sys.executable,'-B',*flags,'make_tables.py'],
                                  cwd=base,capture_output=True)
        for name in TABLES:
            original=(base/name).read_bytes()
            changed=original+b'% deliberate mismatch\n'
            (base/name).write_bytes(changed)
            result=run()
            assert result.returncode!=0
            assert (base/name).read_bytes()==changed
            records.append(dict(control='default_rejects_without_overwrite',file=name,passed=True))
            result=subprocess.run([sys.executable,'-B','make_tables.py','--write-evidence'],
                                  cwd=base,capture_output=True)
            assert result.returncode==0 and (base/name).read_bytes()==original
            records.append(dict(control='explicit_generation_restores_bytes',file=name,passed=True))
        assert run('-O').returncode!=0
        records.append(dict(control='optimized_mode_rejected',passed=True))
        probe="import runpy,resource; runpy.run_path('make_tables.py'); print(resource.getrlimit(resource.RLIMIT_AS))"
        result=subprocess.run([sys.executable,'-B','-c',probe],cwd=base,capture_output=True,text=True)
        assert result.returncode==0 and f'({LIMIT}, {LIMIT})' in result.stdout
        records.append(dict(control='address_space_soft_and_hard_limit',bytes=LIMIT,passed=True))
    (ROOT/'reproduction/table_controls.json').write_text(json.dumps(records,indent=2)+'\n')
    print('PASS',len(records),'table-command controls')

if __name__=='__main__':
    main()
