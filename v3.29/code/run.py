"""Check stored upper witnesses or additionally regenerate all of them."""
from base import *
import tempfile,zlib,subprocess,sys,os,argparse
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--rebuild',action='store_true')
    rebuild=ap.parse_args().rebuild
    print('GST v3.29 | limit',LIMIT,'| rebuild',int(rebuild),flush=True)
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
        assert len(b)==8351101 and sha(b)=='95b3f875932a8f9a6c3b4c1365df6975167c2b8505bd6a41827333c0502359d5'
        (d/'upper').write_bytes(b)
        if rebuild:
            exe('generate',d/'new')
            assert (d/'new').read_bytes()==b
            print('PASS all',len(b),'certificate bytes',flush=True)
        exe('verify',d/'upper',d/'upper.csv',d/'sent')
        same('upper.csv')
        py('hard',d/'sent',d)
        for f in ('candidates.csv','cuts.json','moves.json'):same(f)
        same('universal.json','examples')
        py('spectrum',d)
        for f in ('scores.bin','settings.csv','spectrum.json'):same(f)
        py('audit')
        print('PASS all upper and lower checks')
if __name__=='__main__':main()
