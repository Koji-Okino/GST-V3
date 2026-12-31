"""Repeat standard and supplementary verification logs on an unchanged tree."""
import limit
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
STANDARD = ('cubics122', 'poles126', 'identities_no127', 'no127', 'no127_replay',
            'anti127', 'exception127', 'equalx127', 'directx127', 'prop127',
            'prop_direct', 'controls127', 'documents', 'pdf_check', 'minors127')
SUPPLEMENT = ('reflected127', 'modminors127', 'local127', 'norm127', 'prop_rank127')


def compare(names):
    for key in names:
        out = subprocess.check_output([sys.executable, '-B', str(ROOT/'code'/(key+'.py'))],
                                      cwd=ROOT)
        log = (ROOT/'results'/(key+'.log')).read_bytes()
        assert out.replace(b'\r\n', b'\n') == log.replace(b'\r\n', b'\n'), key
        print(key, 'OK', flush=True)
    print('Matched', len(names), 'verification logs.')


if __name__ == '__main__':
    options = {'': STANDARD + SUPPLEMENT, '--quick': STANDARD[:-1],
               '--standard': STANDARD, '--supplement': SUPPLEMENT}
    if len(sys.argv) > 2 or sys.argv[1:] and sys.argv[1] not in options:
        raise SystemExit('Usage: replay.py [--quick | --standard | --supplement]')
    compare(options[sys.argv[1] if len(sys.argv) == 2 else ''])
