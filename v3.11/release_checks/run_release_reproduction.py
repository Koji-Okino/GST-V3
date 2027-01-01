"""Run the four documented default commands and record Linux wait4 measurements."""
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

LIMIT = 27_500_000_000
resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'release_checks'
EVIDENCE = ('classification.json', 'verification.json', 'graph_results.json',
            'location_profiles.json', 'locations.tex', 'example_table.tex', 'metrics.tex',
            'obstruction62.json', 'one_cell.json') + tuple(
            str(p.relative_to(ROOT)) for p in sorted((ROOT/'certificates').glob('*.json')))

def hashes():
    return {n: hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in EVIDENCE}

def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    if sys.platform != 'linux':
        raise RuntimeError('This measurement runner requires Linux/WSL')
    import numpy
    environment = dict(python=platform.python_version(), numpy=numpy.__version__,
                       platform='Linux', address_space_limit_bytes=LIMIT,
                       measurement='Per-child Linux wait4 ru_maxrss * 1024')
    (OUT/'environment.json').write_text(json.dumps(environment, indent=2)+'\n')
    before = hashes()
    (OUT/'evidence_before.json').write_text(json.dumps(before,indent=2)+'\n')
    records = []
    for script in ('build_evidence.py', 'verify.py', 'check.py', 'make_tables.py'):
        start = time.monotonic()
        with (OUT/(script+'.log')).open('wb') as log:
            proc = subprocess.Popen([sys.executable, '-B', script], cwd=ROOT,
                                    stdout=log, stderr=subprocess.STDOUT)
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        row = dict(script=script, exit=proc.returncode,
                   elapsed_seconds=round(time.monotonic()-start, 3),
                   peak_rss_bytes=usage.ru_maxrss*1024,
                   evidence_unchanged=hashes()==before)
        records.append(row)
        (OUT/'run_summary.json').write_text(json.dumps(records, indent=2)+'\n')
        print(json.dumps(row), flush=True)
        if row['exit'] != 0 or not row['evidence_unchanged']:
            raise RuntimeError('Reproduction failed: '+script)
    print('PASS all four commands; all evidence/table files unchanged', flush=True)

if __name__ == '__main__':
    main()
