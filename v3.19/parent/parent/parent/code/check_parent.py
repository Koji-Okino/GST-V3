"""Check all source bytes and optionally run inherited checks."""
from base import *
import zipfile
import argparse
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--zip')
    p.add_argument('--run',action='store_true')
    opt=p.parse_args()
    sha=lambda b:hashlib.sha256(b).hexdigest()
    db=load('data/inherited.json')
    original=load('previous/reproduction/inputs.json')
    assert len(original)==52 and len(db)==55
    assert original.items()<=db.items()
    for k,v in db.items():assert sha((root/'previous'/k).read_bytes())==v
    print('PASS 55 inherited files, including all 52 monitored inputs',flush=True)
    if opt.zip:
        assert sha(Path(opt.zip).read_bytes())=='455ce9e0379af88cd0e2bb383e6c5f67443ca4737174c3c722225c16a0abeefe'
        with zipfile.ZipFile(opt.zip) as f:
            for k in db:assert f.read(k)==(root/'previous'/k).read_bytes()
        print('PASS GST_v3.15.zip and all 55 byte strings',flush=True)
    if opt.run:
        for name in ('previous','lists','proofs','profiles','reuse','graphs'):
            subprocess.run([sys.executable,'-B','verify_'+name+'.py'],cwd=root/'previous',check=True)
        print('PASS all six inherited checks')
if __name__=='__main__':main()
