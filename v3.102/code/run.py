"""Recompute fourteen logs and nine output tables without writing in the package."""
import limit
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]
names=('samples','jet_check','doubles','extras','reduced','extra_count',
       'treecheck','audit','tree_mutations','order_tables',
       'local_check','jet_direct','sign_recount','tree_paths')
def run(name,*args):
    return subprocess.check_output([sys.executable,'-B','code/'+name+'.py',*args],cwd=ROOT)

def main():
    with TemporaryDirectory() as directory:
        folder=Path(directory)
        for name in names:
            params=('--export',str(folder/'circuits.tsv')) if name=='doubles' else ()
            result=run(name,*params)
            assert result.splitlines()==(ROOT/'results'/(name+'.log')).read_bytes().splitlines(),name
            print(name+'.log matches.',flush=True)
        run('order_tables','--export',str(folder/'orders'))
        run('tree_paths','--export',str(folder/'paths'))
        paths=[*(folder/'paths').iterdir(),folder/'circuits.tsv',*(folder/'orders').iterdir()]
        assert len(paths)==9
        for path in sorted(paths):
            assert path.read_bytes()==(ROOT/'results'/path.name).read_bytes(),path.name
            print(path.name,'matches byte for byte.')
        print('Fourteen mathematical logs and nine tables verified.')
if __name__=='__main__':
    main()
