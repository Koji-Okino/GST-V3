"""GST v3.37 verification for Linux/WSL, using Python 3.11+."""
import sys,subprocess,json,resource,tempfile,platform,time,argparse
from multiprocessing import get_context
from pathlib import Path
from verify import ROOT,rows,sweep,M

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rebuild',action='store_true',help='compile the independent C++17 calculation')
    p.add_argument('--jobs',type=int,choices=range(1,5),default=1)
    p.add_argument('--tables-only',action='store_true')
    p.add_argument('--metrics',type=Path)
    args=p.parse_args();start=time.monotonic()
    if args.metrics and args.metrics.resolve().is_relative_to(ROOT):p.error('select a metrics path outside the package')
    data,witness=rows()
    for name,raw in data.items():assert (ROOT/name).read_bytes()==raw,name
    print('PASS 13 profiles, 351 sign tests, 168 supports, 2512 profile/support/cost witnesses',flush=True)
    if args.rebuild:
        with tempfile.TemporaryDirectory() as tmp:
            exe=Path(tmp)/'direct'
            subprocess.run(['g++','-std=c++17','-O2',str(ROOT/'code/direct.cpp'),'-o',str(exe)],check=True)
            out=subprocess.check_output([str(exe),str(ROOT/'data/posets.txt'),str(ROOT/'data/thirteen_profiles.csv'),tmp])
            for name in ('local.csv','signs.csv','distribution.csv'):
                assert (Path(tmp)/name).read_bytes()==data['results/'+name],name
            assert out==(ROOT/'results/direct.log').read_bytes()
            print(out.decode().strip(),flush=True)
    count=peak=0
    if not args.tables_only:
        tasks=[(r,witness) for r in M.UNIVERSAL]
        with get_context('fork').Pool(args.jobs) as pool:
            for ret,n,mem in pool.imap(sweep,tasks):
                print('PASS',*ret,n,'history pairs',flush=True);count+=n;peak=max(peak,mem)
        assert count==401920
    results=dict(seconds=round(time.monotonic()-start,3),jobs=args.jobs,history_pairs=count,python=platform.python_version(),
        address_space_limit=M.LIMIT,parent_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
        worker_rss_bytes=peak,child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,
        cpp=args.rebuild,tables_only=args.tables_only)
    if args.metrics:args.metrics.write_text(json.dumps(results,sort_keys=True,indent=2)+'\n')
    print('PASS GST v3.37',count,'history pairs',flush=True)
if __name__=='__main__':main()
