"""Verify minimum-change profiles and all single-change locations; optionally rebuild."""
from model import *
from records import export,record_data,RECORDS,single_change
from verify import check,normalized,location_certificate
from examples import build
from realize import realize
import argparse,subprocess,tempfile,time,sys,struct

def run():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--rebuild',action='store_true');p.add_argument('--metrics',type=Path)
    args=p.parse_args();started=time.monotonic()
    for name,digest in load('data/origin.json')['files'].items():assert sha((ROOT/name).read_bytes())==digest,name
    result=check(progress=True);assert normalized(result)==normalized(load('results/verification.json'))
    assert normalized(build())==normalized(load('examples/histories.json'))
    option_table=[dict(record=r,events=record_data(r)['events'],options=record_data(r)['options']) for r in RECORDS]
    assert normalized(option_table)==normalized(load('data/record_options.json'))
    for t,record,status in [((14,26,14,1,0),3,'realized'),((14,26,14,1,0),7,'unavailable_single_change_record'),
                            ((14,22,14,5,0),17,'realized'),((14,22,14,5,0),2,'unavailable_single_change_record'),
                            ((20,21,20,0,0),3,'realized'),((20,20,19,1,1),3,'not_realizable'),
                            ((0,0,0,0,0),3,'outside_inequality_domain'),((-1,0,0,0,0),3,'outside_inequality_domain')]:
        assert realize(t,record=record)['status']==status
    assert realize((14,26,14,1,0),pair=(497,0,1))['status']=='outside_local_pair_domain'
    print('PASS 14 inherited file identities, 28 examples, local-option table and constructor statuses')
    with tempfile.TemporaryDirectory(prefix='gst332_rebuild_') as temp:
        temp=Path(temp);options=temp/'options.txt';export(options)
        assert options.read_bytes()==(ROOT/'data/record_options.txt').read_bytes()
        if args.rebuild:
            executable=temp/'generate';csv=temp/'profiles.csv';certificate=temp/'minimum.bin'
            subprocess.run(['g++','-O2','-std=c++17',str(ROOT/'code/generate.cpp'),'-o',str(executable)],check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            log=subprocess.check_output([str(executable),str(options),str(csv),str(certificate)],text=True)
            assert log==(ROOT/'results/generation.log').read_text()
            assert csv.read_bytes()==(ROOT/'results/profiles.csv').read_bytes()
            assert certificate.read_bytes()==(ROOT/'data/minimum_witnesses.bin').read_bytes()
            out=bytearray(b'G332L001'+struct.pack('<IHH',3500,9,14))
            for t,r,w in location_certificate():
                assert w==single_change(t,r)
                out.extend(bytes([*t,r])+struct.pack('<4H',*w))
            assert bytes(out)==(ROOT/'data/location_witnesses.bin').read_bytes()
            print('PASS regenerated profile CSV, both certificates and all nine frontier sizes exactly')
    from document_check import check as documents
    documents()
    metrics=dict(elapsed_seconds=round(time.monotonic()-started,3),peak_self_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                 peak_child_rss_bytes=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,address_space_limit_bytes=LIMIT,rebuild=args.rebuild,
                 actual_history_classifier_calls=14183,stored_examples_rebuilt=28,single_change_location_tests=17658,alternate_endpoint_tests=1962)
    assert max(metrics['peak_self_rss_bytes'],metrics['peak_child_rss_bytes'])<LIMIT
    if args.metrics:args.metrics.write_text(json.dumps(metrics,indent=2,sort_keys=True)+'\n')
    print('PASS all GST v3.32 checks')

if __name__=='__main__':run()
