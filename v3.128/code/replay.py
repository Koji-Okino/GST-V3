"""Compare fresh program output against the reference logs, without modifying the tree."""
import limit
import argparse
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
STANDARD=('cubics122','gaps128','pq128','pq_terminal128','isotropic128',
          'negative128','controls128','documents','pdf_check')
SUPPLEMENT=('strict128','tests128','negative_check128','modular128')
FULL=('pq_full128','gaussian128')

def compare(names,jobs=1):
    for name in names:
        command=[sys.executable,'-B',str(ROOT/'code'/(name+'.py'))]
        if name=='pq_full128':
            command.extend(['--jobs',str(jobs)])
        fresh=subprocess.check_output(command,cwd=ROOT)
        log=(ROOT/'results'/(name+'.log')).read_bytes()
        assert fresh.replace(b'\r\n',b'\n')==log.replace(b'\r\n',b'\n'),name
        print(name,'OK',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--full',action='store_true',help='Run all 15 checks including complete reconstruction.')
    mode.add_argument('--supplement',action='store_true',help='Only run the four supplementary checks.')
    mode.add_argument('--standard',action='store_true',help='Only run the nine standard checks.')
    mode.add_argument('--determinants',action='store_true',help='Only reconstruct the determinants.')
    parser.add_argument('--jobs',type=int,default=1,choices=range(1,6),
                        help='Only affects integer determinants. Multiple workers require fork.')
    args=parser.parse_args()
    if not (args.supplement or args.determinants):
        compare(STANDARD)
    if not (args.standard or args.determinants):
        compare(SUPPLEMENT)
    if args.full or args.determinants:
        compare(FULL,args.jobs)
    else:
        print('Full determinant reconstruction was skipped.')
