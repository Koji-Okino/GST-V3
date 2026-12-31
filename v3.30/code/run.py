"""Verify the local certificate; optionally regenerate it or rerun GST v3.26.

Python 3.11+, g++ (C++17), Linux/WSL. No third-party Python modules.
Run from any directory. Outputs are deterministic except resource measurements.
"""
from base import *
import argparse, os, subprocess, sys, tempfile, time, zlib
from graphs import export
from terminal import check as terminal_check, parse_walks
from inherit import check as inherited_check
from examples import check as example_check
from audit import check as audit_check
from document_check import check as document_check


def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild',action='store_true')
    parser.add_argument('--solver',type=Path,help='Path to the final v3.26 code/distance.py')
    parser.add_argument('--metrics',type=Path,help='Optional resource JSON output')
    args=parser.parse_args()
    started=time.monotonic()
    with tempfile.TemporaryDirectory(prefix='gst330_') as temp:
        directory=Path(temp);model=directory/'model.txt';cert=directory/'certificate.bin'
        export(model);cert.write_bytes(zlib.decompress((ROOT/'data/closure.zlib').read_bytes()))
        def command(a):return subprocess.check_output(list(map(str,a)),text=True,stderr=subprocess.STDOUT)
        verifier=directory/'verify'
        command(['g++','-std=c++17','-O2',ROOT/'code/verify.cpp','-o',verifier])
        output=command([verifier,model,cert]);print(output,end='')
        assert output==('PASS 20 initial states, 45050 certificate labels\n'
                        'PASS 225532 transition closures, 160 terminal labels\n'
                        'PASS complete certificate consumed\n')
        for name,function in [('terminal',terminal_check),('inherit',inherited_check),('examples',example_check)]:
            actual=function()
            assert json.dumps(actual,sort_keys=True)==json.dumps(load('results/'+name+'.json'),sort_keys=True)
        audit_check()
        document_check()
        if args.rebuild:
            generator=directory/'generate';rebuilt=directory/'rebuilt.bin';walks=directory/'walks.txt'
            command(['g++','-std=c++17','-O2',ROOT/'code/generate.cpp','-o',generator])
            command([generator,model,rebuilt,walks])
            assert rebuilt.read_bytes()==cert.read_bytes()
            assert parse_walks(walks)==load('data/terminal_walks.json')
            assert command([verifier,model,rebuilt])==output
            print('PASS regenerated certificate: 4057772 bytes identical; all 160 witness walks identical')
        if args.solver:
            found=json.loads(command([sys.executable,'-B',ROOT/'code/compare_solver.py',args.solver.resolve()]))
            assert found==load('results/solver.json')
            print('PASS 39 fresh earlier-solver comparisons identical to the stored results')
    metrics=dict(elapsed_seconds=round(time.monotonic()-started,3),
                 peak_self_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                 peak_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,
                 address_space_limit_bytes=LIMIT,rebuild=args.rebuild,solver_rerun=bool(args.solver))
    assert max(metrics['peak_self_rss_bytes'],metrics['peak_child_rss_bytes'])<LIMIT
    if args.metrics:args.metrics.write_text(json.dumps(metrics,indent=2,sort_keys=True)+'\n')
    print('PASS all GST v3.30 checks')


if __name__=='__main__':run()
