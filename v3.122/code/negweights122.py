"""Eight targeted negative controls for the stand-alone reconstruction."""
import limit
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
CHECK = ROOT / 'code' / 'weights122.py'

def check(folder, error=None):
    child = subprocess.run([sys.executable, '-B', str(CHECK), str(folder)],
                           capture_output=True, encoding='utf-8')
    if error is None:
        assert child.returncode == 0, child.stderr
        assert child.stdout == (ROOT / 'results' / 'weights122.log').read_text('utf-8')
        return
    assert child.returncode == 1, child.stderr
    assert 'AssertionError' in child.stderr and error in child.stderr, child.stderr

def run(folder):
    for name in ['cyclic122.json', 'values122.json', 'remaining122.json',
                 'three_left.json', 'orbits.tsv']:
        shutil.copyfile(DATA / name, folder / name)
    check(folder)
    tests = [('weight', 'assert not any(out.values())'),
             ('duplicate index', 'last < k < len(rows)'),
             ('mask', 'len(mask) == length'),
             ('missing leaf', 'assert counts == Counter')]
    for name in ('cyclic122.json', 'values122.json'):
        path = folder / name
        raw = path.read_bytes()
        for case, error in tests:
            data = json.loads(raw)
            leaves = data[0][-1]
            if case == 'weight':
                leaves[0][1][0][1] += 1
            elif case == 'duplicate index':
                leaves[0][1][1][0] = leaves[0][1][0][0]
            elif case == 'mask':
                leaves[0][0][0] = 8
            else:
                leaves.pop()
            path.write_text(json.dumps(data), encoding='ascii')
            check(folder, error)
            print(name, case, 'rejected')
        path.write_bytes(raw)
    check(folder)
    print('Eight alterations rejected at the expected assertions. Restored log verified.')

if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp))
