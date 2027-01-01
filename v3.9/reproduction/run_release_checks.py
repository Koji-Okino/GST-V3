"""Check the unchanged finite evidence and the release's large-cell read note."""
import csv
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
OUT = ROOT / 'reproduction'
EVIDENCE = ('catalog.json', 'onset60.json', 'obstruction62.json', 'short_reads.json',
            'results.json', 'coverage.tex', 'metrics.tex')


def hashes():
    return {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
            for name in EVIDENCE}


def main():
    if not __debug__ or sys.platform != 'linux':
        raise RuntimeError('Use Linux/WSL Python with assertions enabled')
    environment = dict(python=platform.python_version(), platform='Linux',
                       address_space_limit_bytes=LIMIT,
                       measurement='Per-child Linux wait4 ru_maxrss * 1024')
    (OUT / 'release_environment.json').write_text(json.dumps(environment, indent=2) + '\n')
    before = hashes()
    runs = []
    for name in ('build_evidence.py', 'verify.py', 'make_tables.py'):
        start = time.monotonic()
        with (OUT / ('release_' + name + '.log')).open('wb') as log:
            proc = subprocess.Popen([sys.executable, '-B', name], cwd=ROOT,
                                    stdout=log, stderr=subprocess.STDOUT)
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        row = dict(script=name, exit=proc.returncode,
                   elapsed_seconds=round(time.monotonic() - start, 3),
                   peak_rss_bytes=usage.ru_maxrss * 1024,
                   evidence_unchanged=hashes() == before)
        runs.append(row)
        print(json.dumps(row), flush=True)
        assert row['exit'] == 0 and row['evidence_unchanged'], name

    witness = json.loads((ROOT / 'short_reads.json').read_text())
    states = [(a, b) for a in range(9) for b in range(a, 9)]
    labels = dict(zip(states, witness['labels']))
    cells = []
    for c, d, expected_size, expected_six, expected_bits in (
            (7, 0, 36, 35, 7), (8, 1, 36, 36, 6), (8, 0, 45, 43, 7)):
        values = [value for (a, b), value in labels.items() if d <= a <= b <= c]
        minimum = next(bits for bits in range(8)
                       if len({v % (1 << bits) for v in values}) == len(values))
        distinct_six = len({v % 64 for v in values})
        assert (len(values), distinct_six, minimum) == (
            expected_size, expected_six, expected_bits)
        cells.append(dict(cell=f'T_{c},{d}', states=len(values),
                          distinct_six_bit_prefixes=distinct_six,
                          minimum_read_bits_for_this_table=minimum))

    with (ROOT / 'SOURCES.csv').open(newline='') as f:
        inherited = list(csv.DictReader(f))
    for row in inherited:
        assert hashlib.sha256((ROOT / row['member']).read_bytes()).hexdigest() == row['member_sha256']
    assert len(inherited) == 11
    result = dict(runs=runs, large_cell_reads=cells, inherited_hashes_checked=len(inherited),
                  evidence_sha256=before, evidence_unchanged=hashes() == before,
                  full_graph_check_rerun=False,
                  full_graph_log_retained='check.py.log',
                  independent_scientific_verification=False)
    (OUT / 'release_check_summary.json').write_text(json.dumps(result, indent=2) + '\n')
    print('PASS release evidence checks, large-cell reads, and 11 inherited module hashes')


if __name__ == '__main__':
    main()
