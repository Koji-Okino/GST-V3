"""Check the v3.107 and v3.106 inputs and reproduce 15 logs and 13 tables."""
import limit
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
JOBS = {
    'pencil_check': (),
    'heights': ('decision.tsv', 'remaining.tsv'),
    'transfer': ('transfer.tsv', 'remaining47.tsv'),
    'lifted': (),
    'marks': ('marks.tsv', 'remaining30.tsv'),
    'linear': ('linear.tsv', 'remaining6.tsv'),
    'recovery': (),
    'nodes': (),
    'summary': (),
    'contact': ('contact.tsv',),
    'eleven': ('eleven.tsv',),
    'centers': (),
    'extra': (),
    'saturated': ('saturated16.tsv',),
    'bounds': ('remaining138.tsv',),
    'documents': (),
}

OLD_JOBS = ('pencil_check', 'heights', 'transfer', 'lifted', 'marks',
            'linear', 'recovery', 'nodes', 'summary')
FILES107 = sorted(
    ['code/' + s + '.py' for s in ('limit', *OLD_JOBS)]
    + ['data/' + s + '.json' for s in ('heights', 'linear', 'marks', 'transfer')]
    + ['results/' + s + '.log' for s in OLD_JOBS if s != 'pencil_check']
    + ['results/final.tsv', 'results/pencil.tsv']
    + ['results/' + name for job in OLD_JOBS for name in JOBS[job]]
)
FILES106 = ['data/survivors.txt', 'results/f_assignments.tsv']
assert len(set(FILES107)) == len(FILES107) == 32
assert set(FILES106).isdisjoint(FILES107)
SOURCES = (
    ('GST_v3.107_distribution.zip',
     'baefce69c0a3445f9c8207fb5ba73d6c3ebe2994dd907f5cd79fb6c60a95515e', FILES107),
    ('GST_v3.106_distribution.zip',
     'ba5cadd9df233254df851f8f8578e65bc413404aaf7cd87c759edaa579303233', FILES106),
)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def inventory():
    lines = []
    for name, sha, files in SOURCES:
        lines.append(sha + '  ' + name)
        lines.extend(digest(ROOT / p) + '  ' + p for p in files)
    return lines


def verify_source(archive107=None, archive106=None):
    assert (ROOT / 'data/source_sha256.txt').read_text('ascii').splitlines() == inventory()
    print(len(FILES107) + len(FILES106), 'inherited file digests verified.')
    for archive, (name, sha, files) in zip((archive107, archive106), SOURCES, strict=True):
        if archive is None:
            continue
        assert digest(archive) == sha, 'Unexpected predecessor ZIP digest for ' + name
        with zipfile.ZipFile(archive) as z:
            for p in files:
                assert z.read(p) == (ROOT / p).read_bytes(), p
        print(len(files), 'files matched against', name)


def main():
    if len(sys.argv) > 3:
        raise SystemExit('Usage: python -B code/replay.py [' + SOURCES[0][0]
                         + ' [' + SOURCES[1][0] + ']]')
    verify_source(*sys.argv[1:])
    env = {**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'PYTHONIOENCODING': 'utf-8'}
    logs = tables = 0
    with tempfile.TemporaryDirectory() as tmp:
        for job, names in JOBS.items():
            paths = [Path(tmp) / name for name in names]
            cmd = [sys.executable, '-B', 'code/' + job + '.py', *map(str, paths)]
            output = subprocess.check_output(cmd, cwd=ROOT, env=env)
            stored = ROOT / 'results' / ('pencil.tsv' if job == 'pencil_check' else job + '.log')
            assert output.replace(b'\r\n', b'\n') == stored.read_bytes(), stored.name
            for path in paths:
                assert path.read_bytes() == (ROOT / 'results' / path.name).read_bytes(), path.name
            logs += int(job != 'pencil_check')
            tables += len(paths) + int(job == 'pencil_check')
            print(job, 'OK', flush=True)
    regenerated = {'pencil.tsv'} | {name for names in JOBS.values() for name in names}
    inputs = {'final.tsv', 'f_assignments.tsv'}
    assert inputs.isdisjoint(regenerated)
    assert {p.name for p in (ROOT / 'results').glob('*.tsv')} == regenerated | inputs
    assert (logs, tables) == (15, len(regenerated)) == (15, 13)
    print(logs, 'logs and', tables, 'TSV files reproduced.')


if __name__ == '__main__':
    main()
