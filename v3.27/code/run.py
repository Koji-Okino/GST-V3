"""Run all programs below one address-space ceiling, with temporary outputs."""
import argparse, os, subprocess, sys, tempfile, zlib
from base import ROOT, LIMIT, Path, sha

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--rebuild',action='store_true',help='also regenerate the uncompressed forest')
    args=parser.parse_args()
    print('GST v3.27 | limit',LIMIT,'| regenerate',int(args.rebuild),flush=True)
    with tempfile.TemporaryDirectory() as temp:
        d=Path(temp)
        def py(name,*a):
            subprocess.run([sys.executable,'-B',ROOT/'code'/name,*a],check=True)
        def compare(name,folder='results'):
            assert (d/name).read_bytes()==(ROOT/folder/name).read_bytes(),name
        def binary(name,*a):
            subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3','-Wall','-Wextra','-pedantic',
                            ROOT/'code'/(name+'.cpp'),'-o',d/name],check=True)
            subprocess.run([d/name,d/'model',*a],check=True)
        py('model.py',d/'model',d/'rows.json')
        compare('rows.json')
        b=zlib.decompress((ROOT/'data/forest.zlib').read_bytes())
        assert sha(b)=='95892ae7d85b0821bf22be91e28fa148bcb26daf32c11992b0d68326bfa43f0e'
        (d/'tree').write_bytes(b)
        if args.rebuild:
            binary('generate',d/'newtree')
            assert (d/'newtree').read_bytes()==b
            print('PASS regenerated forest',len(b),'bytes',flush=True)
        binary('verify',d/'tree',d/'table.csv',d/'masks.txt',d/'square.txt')
        py('census.py',d)
        py('detours.py',d/'detours.json')
        py('example.py',d)
        for n in ['table.csv','masks.txt','summary.json','detours.json','example.json']:compare(n)
        for n in ['equal1.json','equal13.json','gap19.json']:compare(n,'examples')
        print('PASS all six result tables and three input examples',flush=True)
        py('routes.py','--output',d/'routes.json')
        compare('routes.json')

if __name__=='__main__':main()
