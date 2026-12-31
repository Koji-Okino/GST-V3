"""Compare each verification program's output against the archived log."""
import limit
import argparse, subprocess, sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
standard=("cubic137","quartic137","endpoint137","documents","pdf_check")
supplement=("dense137","changes137","direct137","degrees137","slices137")
audit=('weights137','shift137','grid137')
groups={'standard':standard, 'supplement':supplement, 'full':standard+supplement, 'audit':audit}
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    opts=parser.add_mutually_exclusive_group()
    for mode in groups:
        opts.add_argument('--'+mode,action='store_const',const=mode,dest='mode')
    mode=parser.parse_args().mode or 'standard'
    names=groups[mode]
    logs,programs=('audit','audit') if mode=='audit' else ('results','code')
    for name in names:
        target=(root/logs/(name+'.log')).read_bytes()
        actual=subprocess.check_output([sys.executable,'-B',str(root/programs/(name+'.py'))],cwd=root)
        assert actual.replace(b'\r\n',b'\n')==target.replace(b'\r\n',b'\n'),name
        print(name,'OK',flush=True)
    print('All',len(names),'selected logs match.')
