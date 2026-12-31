"""Check stored upper witnesses or additionally regenerate all of them."""
from base import *
import tempfile,zlib,subprocess,sys,os,argparse
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--rebuild',action='store_true')
    rebuild=ap.parse_args().rebuild
    print('GST v3.28 | limit',LIMIT,'| rebuild',int(rebuild),flush=True)
    with tempfile.TemporaryDirectory() as temp:
        d=Path(temp)
        def run(*a):subprocess.run(a,check=True,cwd=ROOT)
        def py(name,*a):run(sys.executable,'-B',ROOT/'code'/(name+'.py'),*a)
        def exe(name,*a):
            run(os.environ.get('CXX','g++'),'-O3','-std=c++17','-Wall','-Wextra','-pedantic',
                ROOT/'code'/(name+'.cpp'),'-o',d/name)
            run(d/name,d/'model',*a)
        def same(name,folder='results'):
            assert (d/name).read_bytes()==(ROOT/folder/name).read_bytes(),name
        py('model',d/'model',d/'model.json')
        same('model.json')
        b=zlib.decompress((ROOT/'data/upper.zlib').read_bytes())
        assert len(b)==10827231 and sha(b)=='6a9199d0f216df9e4079bb6bff8857b3ebad602a3fe8d4cb3bad169be4184ab9'
        (d/'upper').write_bytes(b)
        if rebuild:
            exe('generate',d/'new')
            assert (d/'new').read_bytes()==b
            print('PASS all',len(b),'certificate bytes',flush=True)
        exe('verify',d/'upper',d/'upper.csv')
        same('upper.csv')
        py('sharp',d/'sharp.json')
        same('sharp.json')
        py('witness',d)
        same('witness.json')
        for g in (35,41,42,43):same('gap%d.json'%g,'examples')
        py('audit')
        print('PASS all upper and lower checks')
if __name__=='__main__':main()
