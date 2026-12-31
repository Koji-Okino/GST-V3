"""Reproduce GST v3.36 with record 3 matched; assertions must remain enabled."""
from pathlib import Path
import argparse,json,platform,resource,time
from criterion import LIMIT
from verify import ROOT,proof_outputs,verify_histories
from rebuild import independent
def run():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--rebuild',action='store_true');p.add_argument('--metrics',type=Path);a=p.parse_args()
    start=time.monotonic();summary,data,certificate=proof_outputs()
    for name,raw in data.items():assert (ROOT/name).read_bytes()==raw,name
    print('PASS 12656 profiles, structural obstructions, 145 special scenarios and 922 complete witnesses',flush=True)
    print('PASS zero-cost complement by capacities and subset sums: 12656 = 1045 + 7 + 920 + 1 + 10683',flush=True)
    counts=verify_histories(certificate)
    if a.rebuild:
        log,stages=independent(data)
        assert log==(ROOT/'results/independent.log').read_bytes()
        assert stages==(ROOT/'results/dp_stages.csv').read_bytes()
        print(log.decode().strip(),flush=True)
    from document_check import check
    check()
    metrics=dict(elapsed_seconds=round(time.monotonic()-start,3),peak_self_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                 peak_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,address_space_limit_bytes=LIMIT,
                 python_version=platform.python_version(),rebuild=a.rebuild,**counts)
    assert max(metrics['peak_self_rss_bytes'],metrics['peak_child_rss_bytes'])<LIMIT
    if a.metrics:a.metrics.write_text(json.dumps(metrics,indent=2,sort_keys=True)+'\n')
    print('PASS all GST v3.36 checks',flush=True)
if __name__=='__main__':run()
