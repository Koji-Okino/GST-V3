"""Recompute the selected certificates and compare each complete log."""
import limit
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess, sys

root=Path(__file__).resolve().parents[1]
standard=("centers143","contact143","integral143","residues143","star143","quadric143","documents","pdf_check")
supplement=("recompute143","trace143","layers143","columns143")
groups={"standard":standard, "supplement":supplement,"full":supplement+standard}

def check(name,serial):
    expected=(root/'results'/(name+'.log')).read_bytes()
    cmd=[sys.executable,'-B',str(root/'code'/(name+'.py'))]
    if serial and name in ('layers143','columns143'):
        cmd.extend(['--jobs','1'])
    actual=subprocess.check_output(cmd,cwd=root)
    assert actual.replace(b'\r\n',b'\n')==expected.replace(b'\r\n',b'\n'),name
    return name

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    opts=parser.add_mutually_exclusive_group()
    for mode in groups:
        opts.add_argument('--'+mode,action='store_const',const=mode,dest='mode')
    parser.add_argument('--serial',action='store_true',help='run one check and one worker at a time')
    args=parser.parse_args()
    names=groups[args.mode or 'standard']
    with ThreadPoolExecutor(max_workers=1 if args.serial else 4) as pool:
        tasks=[pool.submit(check,n,args.serial) for n in names]
        for task in as_completed(tasks):
            print(task.result(),'OK',flush=True)
    print('All',len(names),'selected logs match.')
