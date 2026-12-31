"""Verify the existence cover; optionally regenerate it and rerun the earlier solver."""
from model import *
from verify import check
from examples import build,compare
import argparse,subprocess,tempfile,time,sys,csv,io


def normalized(x):return json.dumps(json.loads(json.dumps(x)),sort_keys=True)

def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild',action='store_true')
    parser.add_argument('--solver',type=Path)
    parser.add_argument('--metrics',type=Path)
    args=parser.parse_args();started=time.monotonic()
    for name,digest in load('data/origin.json')['files'].items():assert sha((ROOT/name).read_bytes())==digest
    found=check(progress=True);assert normalized(found)==normalized(load('results/verification.json'))
    histories=build();assert normalized(histories)==normalized(load('examples/histories.json'))
    expected=load('results/solver.json');assert expected['queries']==len(expected['records'])==72
    byname={r['name']:r for r in histories}
    for row in expected['records']:
        item=byname[row['name']];assert (row['distance'],row['K'])==(item['distance'],item['K'])
        assert row['distance']-row['L']==row['gap']==({'zero':41,'probe':43}[row['system']])
    output=io.StringIO(newline='');writer=csv.writer(output,lineterminator='\n');writer.writerow(['a','b','c','e','f','realizable','matching_paths'])
    for t in formal_profiles():writer.writerow([*t,int(not forbidden(t)),int(__import__('fixed').find(t) is not None)])
    assert output.getvalue()==(ROOT/'results/profiles.csv').read_text()
    print('PASS inherited-file identities, 36 sample histories, 72 stored distances and aggregate CSV')
    with tempfile.TemporaryDirectory(prefix='gst331_rebuild_') as temp:
        temp=Path(temp);model=temp/'components.txt';export(model)
        assert model.read_bytes()==(ROOT/'data/components.txt').read_bytes()
        if args.rebuild:
            executable=temp/'generate';certificate=temp/'witnesses.bin'
            subprocess.run(['g++','-O2','-std=c++17',str(ROOT/'code/generate.cpp'),'-o',str(executable)],check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            log=subprocess.check_output([str(executable),str(model),str(certificate)],text=True)
            assert log==(ROOT/'results/generation.log').read_text()
            assert certificate.read_bytes()==(ROOT/'data/witnesses.bin').read_bytes()
            print('PASS regenerated 227626-byte certificate and all 13 frontier counts exactly')
        if args.solver:
            actual=compare(args.solver,histories);assert normalized(actual)==normalized(expected)
            print('PASS 72 fresh GST v3.26 distance queries, including all 20 local pairs')
    from document_check import check as documents
    documents()
    metrics=dict(elapsed_seconds=round(time.monotonic()-started,3),peak_self_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                 peak_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,
                 address_space_limit_bytes=LIMIT,rebuild=args.rebuild,solver_rerun=bool(args.solver))
    assert max(metrics['peak_self_rss_bytes'],metrics['peak_child_rss_bytes'])<LIMIT
    if args.metrics:args.metrics.write_text(json.dumps(metrics,indent=2,sort_keys=True)+'\n')
    print('PASS all GST v3.31 checks')

if __name__=='__main__':run()
