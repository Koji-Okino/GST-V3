"""Run proof and document checks, comparing complete logs."""
import limit
import argparse, subprocess, sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
standard=("real138","four138","cubics138","half138","leading138","factors138","slices138","documents","pdf_check")
supplement=("dense138","fullfour138","cubicsmod138","cross138")
groups={'standard':standard, 'supplement':supplement, 'full':standard+supplement}
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    opts=parser.add_mutually_exclusive_group()
    for mode in groups:
        opts.add_argument('--'+mode,action='store_const',const=mode,dest='mode')
    names=groups[parser.parse_args().mode or 'standard']
    for name in names:
        target=(root/'results'/(name+'.log')).read_bytes()
        actual=subprocess.check_output([sys.executable,'-B',str(root/'code'/(name+'.py'))],cwd=root)
        assert actual.replace(b'\r\n',b'\n')==target.replace(b'\r\n',b'\n'),name
        print(name,'OK',flush=True)
    print('All',len(names),'selected logs match.')
