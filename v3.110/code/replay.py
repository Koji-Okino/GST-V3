"""Run the numerical certificates in a temporary directory, then compare bytes."""
import limit
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,os,sys,hashlib,tempfile,zipfile,subprocess

ROOT=Path(__file__).resolve().parents[1]
results=ROOT/'results'
def digest(data):return hashlib.sha256(data).hexdigest()
def prior(path):
    lines=(ROOT/'data/source_sha256.txt').read_text('ascii').splitlines()
    entries=[s.split('  ') for s in lines]
    h,n=entries.pop(0)
    assert n=='GST_v3.109_distribution.zip' and h=='efad3c02655b1cc6f68c6f7b67701c99ef4d0b48386744774a05a2e29432d442'
    assert len(entries)==len(set(t for s,t in entries))==13
    for sha,name in entries:assert digest((ROOT/name).read_bytes())==sha,name
    print('Verified 13 inherited file digests.',flush=True)
    if path:
        assert digest(path.read_bytes())==h
        with zipfile.ZipFile(path) as z:
            for sha,name in entries:assert z.read(name)==(ROOT/name).read_bytes(),name
        print('v3.109 ZIP and 13 inherited files verified directly.',flush=True)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('previous_zip',nargs='?',type=Path)
    parser.add_argument('--parallel',action='store_true',help='Use four limited workers on POSIX systems.')
    args=parser.parse_args()
    if args.parallel:
        if limit.resource is None or not hasattr(limit.resource,'RLIMIT_AS'):
            parser.error('Parallel mode requires RLIMIT_AS.')
        soft,hard=limit.resource.getrlimit(limit.resource.RLIMIT_AS)
        limit.resource.setrlimit(limit.resource.RLIMIT_AS,(min(soft,6_000_000_000),hard))
    prior(args.previous_zip)
    jobs=['routes','pair_alt','thirteen','special','second','last','stationary','stationary_check','identities','crosscheck','documents']
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1')
    with tempfile.TemporaryDirectory() as folder:
        base=Path(folder)
        def run(name):
            cmd=[sys.executable,'-B',str(ROOT/'code'/(name+'.py'))]
            if name in ('routes','last','thirteen'):cmd.append(folder)
            out=subprocess.run(cmd,cwd=folder,env=env,stdout=subprocess.PIPE,check=True)
            data=out.stdout.replace(b'\r\n',b'\n')
            if data!=(results/(name+'.log')).read_bytes():raise AssertionError(name+' log differs')
            print(name+' matched.',flush=True)
        with ThreadPoolExecutor(max_workers=4 if args.parallel else 1) as pool:
            list(pool.map(run,jobs))
        names=['balance','stages','last27','initial13','remaining51','stages13']
        for n in names:
            name=n+'.tsv'
            assert (base/name).read_bytes()==(results/name).read_bytes(),name
        assert {p.name for p in base.glob('*.tsv')}=={n+'.tsv' for n in names}
        print('All 11 logs and all 6 regenerated TSV files matched exactly.')
if __name__=='__main__':main()
