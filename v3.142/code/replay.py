"""Run selected proof and distribution checks, comparing complete logs."""
import limit
import argparse, subprocess, sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
root=Path(__file__).resolve().parents[1]
standard=("common142","quintic142","even142","faces142","edges142","exceptional142","documents","pdf_check")
supplement=("bivariate139","alternate142")
groups={'standard':standard,'supplement':supplement,'full':standard+supplement}

def check(name):
    target=(root/'results'/(name+'.log')).read_bytes()
    actual=subprocess.check_output([sys.executable,'-B',str(root/'code'/(name+'.py'))],cwd=root)
    assert actual.replace(b'\r\n',b'\n')==target.replace(b'\r\n',b'\n'),name
    return name

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    opts=parser.add_mutually_exclusive_group()
    for mode in groups:
        opts.add_argument('--'+mode,action='store_const',const=mode,dest='mode')
    parser.add_argument('--serial',action='store_true',help='run one check at a time')
    args=parser.parse_args()
    names=groups[args.mode or 'standard']
    with ThreadPoolExecutor(max_workers=1 if args.serial or args.mode=='supplement' else 2) as pool:
        tasks=[pool.submit(check,n) for n in names]
        for task in as_completed(tasks):
            print(task.result(),'OK',flush=True)
    print('All',len(names),'selected logs match.')
