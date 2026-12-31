"""Run selected checks and compare every line to the log in results/."""
import limit
import argparse
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parents[1]
standard = ('cross129', 'identities129', 'connect129', 'minus129', 'leading129',
            'rotation129', 'terminal129', 'constant129', 'opposite129', 'documents', 'pdf_check')
supplement = ('general129', 'extra129', 'quotient129')
groups = {'standard': standard, 'supplement': supplement,
          'determinants': ('full129',), 'exact': ('exact129',),
          'full': standard + supplement + ('full129', 'exact129')}


def main():
    p = argparse.ArgumentParser()
    mode = p.add_mutually_exclusive_group()
    for name, entries in groups.items():
        mode.add_argument('--'+name, action='store_const', const=name, dest='mode',
                          help='Run ' + ', '.join(entries))
    p.add_argument('--jobs', type=int, default=1,
                   help='Workers for direct integer reconstruction only (default 1).')
    opt = p.parse_args()
    names = groups[opt.mode] if opt.mode else standard + supplement
    if opt.jobs < 1 or (opt.jobs != 1 and 'exact129' not in names):
        p.error('Use a positive worker count with --exact or --full.')
    for name in names:
        args = [sys.executable, '-B', str(root / 'code' / (name+'.py'))]
        if name == 'exact129':
            args += ['--jobs', str(opt.jobs)]
        out = subprocess.check_output(args, cwd=root)
        stored = (root / 'results' / (name+'.log')).read_bytes()
        assert out.replace(b'\r\n', b'\n') == stored.replace(b'\r\n', b'\n'), name
        print(name, 'OK', flush=True)
    print('All', len(names), 'selected logs match.')


if __name__ == '__main__':
    main()
