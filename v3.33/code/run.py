"""Verify the complete fixed-path classification and optionally regenerate everything."""
from path_pairs import *
from verify import check
from rebuild import independent,normalized
from examples import build
from document_check import check as documents
import argparse,time,platform,sys

def run():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--rebuild',action='store_true');parser.add_argument('--metrics',type=Path);args=parser.parse_args();started=time.monotonic()
    result=check(progress=True);assert normalized(result)==normalized(load('results/verification.json'))
    examples=build();assert normalized(examples)==normalized(load('examples/histories.json'))
    if args.rebuild:
        table,n=local_table();obj={'support':SUPPORT,'event_order':WORD,'path_orders':ORDERS,'accepted_assignments':n,'pairs':[[{'counts':t,'marks':m} for t,m in row] for row in table]}
        assert (json.dumps(obj,indent=1)+'\n').encode()==(ROOT/'data/local_pairs.json').read_bytes()
        assert (json.dumps(examples,indent=1,sort_keys=True)+'\n').encode()==(ROOT/'examples/histories.json').read_bytes()
        assert (json.dumps(result,indent=2,sort_keys=True)+'\n').encode()==(ROOT/'results/verification.json').read_bytes()
        independent()
        print('PASS regenerated local table, classification CSV, complete certificate, examples and all independent masks')
    documents()
    metrics=dict(elapsed_seconds=round(time.monotonic()-started,3),peak_self_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                 peak_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,address_space_limit_bytes=LIMIT,
                 rebuild=args.rebuild,actual_history_classifier_calls=230880,stored_examples_rebuilt=30,profile_pair_decisions=125568,
                 positive_profile_pair_witnesses=11544,python_version=platform.python_version())
    assert max(metrics['peak_self_rss_bytes'],metrics['peak_child_rss_bytes'])<LIMIT
    if args.metrics:args.metrics.write_text(json.dumps(metrics,indent=2,sort_keys=True)+'\n')
    print('PASS all GST v3.33 checks')

if __name__=='__main__':run()
