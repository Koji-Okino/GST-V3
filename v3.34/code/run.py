"""Reproduce the v3.34 finite proof and all saved constructive witnesses."""
from pathlib import Path
import argparse,json,platform,resource,time
from criterion import LIMIT
from verify import ROOT,outputs
from rebuild import independent


def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild',action='store_true');parser.add_argument('--metrics',type=Path)
    args=parser.parse_args();start=time.monotonic()
    result,data=outputs()
    for name,raw in data.items():assert (ROOT/name).read_bytes()==raw,name
    if args.rebuild:
        log=independent(data);assert (ROOT/'results/independent.log').read_bytes()==log
        print(log.decode().strip())
    from document_check import check
    check()
    metrics=dict(elapsed_seconds=round(time.monotonic()-start,3),peak_self_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                 peak_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,address_space_limit_bytes=LIMIT,
                 python_version=platform.python_version(),rebuild=args.rebuild,total_history_calls=result['total_history_calls'],
                 formal_profiles=12656,fixed_direction_decisions=3924,inherited_ordered_pair_decisions=125568)
    assert max(metrics['peak_self_rss_bytes'],metrics['peak_child_rss_bytes'])<LIMIT
    if args.metrics:args.metrics.write_text(json.dumps(metrics,indent=2,sort_keys=True)+'\n')
    print('PASS all GST v3.34 checks')


if __name__=='__main__':run()
