"""Run one verification command and write its log and resource receipt.

Usage: python3 -B code/measure.py OUTPUT_STEM COMMAND [ARG ...]
Write outputs outside the released extraction. All child processes inherit
the address-space limit. Peak child RSS is a per-process high-water mark,
not the sum of simultaneous processes. On Linux it is reported in bytes.
"""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

LIMIT = 27_500_000_000


def main():
    if not __debug__:
        raise RuntimeError('Run without -O')
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))
    stem = Path(sys.argv[1])
    command = sys.argv[2:]
    env = os.environ.copy()
    env.pop('PYTHONOPTIMIZE', None)
    env.update(PYTHONDONTWRITEBYTECODE='1', PYTHONHASHSEED='0',
               LC_ALL='C', OPENBLAS_NUM_THREADS='1')
    start = time.perf_counter()
    with stem.with_suffix('.log').open('wb') as f:
        result = subprocess.run(command, stdout=f, env=env)
    elapsed = time.perf_counter() - start
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    peak_bytes = peak if sys.platform == 'darwin' else peak * 1024
    log = stem.with_suffix('.log').read_bytes()
    receipt = dict(command=command, python=sys.version.split()[0],
                   elapsed_seconds=round(elapsed, 3), peak_child_rss_bytes=peak_bytes,
                   limit=LIMIT, exit=result.returncode, bytes=len(log),
                   sha256=hashlib.sha256(log).hexdigest())
    stem.with_suffix('.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps(receipt, sort_keys=True))
    if result.returncode:
        raise SystemExit(result.returncode)


if __name__ == '__main__':
    main()
