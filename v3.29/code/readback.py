"""Recompute the four logs in a fresh extraction and compare external files.

Write stdout outside the extraction. The previous release files are read as data only.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import resource
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
LIMIT = 27_500_000_000
PDF = 'GST_v3.29_EN.pdf'
EXCLUDED = ('results/readback.json', 'SHA256SUMS.txt')


def digest(data):
    return hashlib.sha256(data).hexdigest()


def payload():
    """Hash sorted sha256sum lines, omitting the two self-referential files."""
    names = sorted(p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*')
                   if p.is_file() and p.relative_to(ROOT).as_posix() not in EXCLUDED)
    index = ''.join(f"{digest((ROOT / n).read_bytes())}  {n}\n" for n in names)
    return {'files': len(names), 'index_sha256': digest(index.encode()),
            'excluded': list(EXCLUDED)}


def main():
    if not __debug__:
        raise RuntimeError('Run without -O')
    resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('standalone_pdf', type=Path)
    parser.add_argument('previous_zip', type=Path)
    parser.add_argument('previous_pdf', type=Path)
    args = parser.parse_args()
    standalone = args.standalone_pdf.resolve()
    if standalone.samefile(ROOT / PDF):
        raise ValueError('Supply the separate PDF outside the extraction')
    pdf = standalone.read_bytes()
    assert pdf == (ROOT / PDF).read_bytes(), 'Standalone PDF differs from the enclosed copy'
    before = payload()
    checks = [
        ('origin', [sys.executable, '-B', 'code/model.py', 'origin',
                    str(args.previous_zip.resolve()), str(args.previous_pdf.resolve())]),
        ('check', ['bash', 'run.sh']),
        ('rebuild', ['bash', 'run.sh', '--rebuild']),
        ('nine_rows', [sys.executable, '-B', 'code/nine_rows.py']),
    ]
    verified = {}
    env = os.environ.copy()
    env.pop('PYTHONOPTIMIZE', None)
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    for name, command in checks:
        print('Verifying ' + name, file=sys.stderr, flush=True)
        expected = (ROOT / 'results' / (name + '.log')).read_bytes()
        actual = subprocess.check_output(command, cwd=ROOT, env=env)
        assert actual == expected, name + ' output differs'
        verified[name] = {'bytes': len(actual), 'sha256': digest(actual), 'exit': 0}
    assert payload() == before, 'The extracted files changed during verification'
    result = {'version': 'v3.29', 'payload': before, 'limit_bytes': LIMIT,
              'standalone_pdf_sha256': digest(pdf), 'logs_identical': verified,
              'independent_scientific_verification': False}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
