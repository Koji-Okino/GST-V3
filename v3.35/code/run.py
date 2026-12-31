"""Reproduce the v3.35 finite proof and complete optimizer constructions."""
from pathlib import Path
import argparse,json,platform,resource,time
from criterion import LIMIT
from verify import ROOT,outputs
from rebuild import independent

def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rebuild',action='store_true');p.add_argument('--metrics',type=Path)
    a=p.parse_args();start=time.monotonic();result,data=outputs()
    for name,raw in data.items():assert (ROOT/name).read_bytes()==raw,name
    if a.rebuild:
        log=independent(data);assert (ROOT/'results/independent.log').read_bytes()==log;print(log.decode().strip(),flush=True)
    from document_check import check
    check()
    metrics=dict(elapsed_seconds=round(time.monotonic()-start,3),peak_self_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                 peak_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,address_space_limit_bytes=LIMIT,
                 python_version=platform.python_version(),rebuild=a.rebuild,total_history_calls=result['total_history_calls'],
                 formal_profiles=12656,scenario_profile_counts=135378,optimal_pair_decisions=7848)
    assert max(metrics['peak_self_rss_bytes'],metrics['peak_child_rss_bytes'])<LIMIT
    if a.metrics:a.metrics.write_text(json.dumps(metrics,indent=2,sort_keys=True)+'\n')
    print('PASS all GST v3.35 checks',flush=True)

if __name__=='__main__':run()
