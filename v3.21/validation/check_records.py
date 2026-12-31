"""Audit packaged run records. Use --replay for a fresh local readback test."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'results'
LIMIT = 27_500_000_000
if not __debug__:
    raise RuntimeError('Enable assertions')
resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))


def data(stem):
    return json.loads((RESULTS / (stem + '.json')).read_bytes())


def log(stem):
    return (RESULTS / (stem + '.log')).read_bytes()


def verify_manifest():
    entries = {}
    for line in (ROOT / 'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
        digest, name = line.split('  ', 1)
        assert name not in entries
        entries[name] = digest
    for name, digest in entries.items():
        p = ROOT / name
        assert ROOT in p.resolve().parents
        assert sha256(p.read_bytes()).hexdigest() == digest, name
    print('PASS', len(entries), 'SHA-256 entries')


def verify_logs():
    for stem in ('input_local', 'final_graded', 'final_cuts', 'final_replay', 'final_replay_full'):
        r = data(stem)
        assert r['exit'] == 0 and r['limit_bytes'] == LIMIT
        assert r['log_sha256'] == sha256(log(stem)).hexdigest()
        assert 0 < r['child_peak_rss_bytes'] <= LIMIT and r['seconds'] > 0
        assert not r['independent_scientific_verification']
    assert log('final_replay') == log('replay')
    first, local = log('input_local').split(b'\n', 1)
    assert first == b'PASS 206 unchanged inherited files'
    assert log('final_replay_full') == first + b'\n' + log('parent_full') + local
    assert log('final_replay').startswith(first + b'\n')
    assert log('final_replay').endswith(local)
    assert b'2880 distinct graded endpoint pairs' in log('final_graded')
    assert b'148960 distance comparisons' in log('final_cuts')
    assert log('final_manuscripts') == log('manuscripts')
    pdf = data('final_pdf_check')
    raw = (ROOT / pdf['filename']).read_bytes()
    assert len(raw) == pdf['bytes'] and sha256(raw).hexdigest() == pdf['sha256']
    print('PASS five measured runs, log correspondence, manuscript checks and PDF digest')


def replay():
    # The command writes only to stdout. Capture it outside the extracted tree.
    for stem in ('input_local', 'final_graded', 'final_cuts', 'final_manuscripts'):
        cmd = (data(stem)['command'] if stem != 'final_manuscripts'
               else ['python3', '-B', 'validation/check_manuscripts.py'])
        # Execute only the fixed set of documented local commands.
        assert cmd == {
            'input_local': ['bash', 'run.sh', 'local'],
            'final_graded': ['python3', '-B', 'validation/check_graded.py'],
            'final_cuts': ['python3', '-B', 'validation/check_cuts.py'],
            'final_manuscripts': ['python3', '-B', 'validation/check_manuscripts.py'],
        }[stem]
        start = time.monotonic()
        env = {**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1'}
        env.pop('PYTHONOPTIMIZE', None)
        result = subprocess.run(cmd, cwd=ROOT, env=env, stdout=subprocess.PIPE, check=True)
        elapsed = time.monotonic() - start
        assert result.stdout == log(stem), stem
        print('PASS', stem, 'matched', sha256(result.stdout).hexdigest(),
              'seconds', round(elapsed, 3), flush=True)
    print('Largest child RSS in bytes across this replay:',
          resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', action='store_true')
    args = parser.parse_args()
    verify_manifest()
    verify_logs()
    if args.replay:
        replay()
