"""Check the source v3.29 ZIP, its manifest, PDF and the eight inherited inputs."""
from base import *
import sys,zipfile


def check(zip_path,pdf_path):
    origin=load('data/origin.json')
    assert sha(Path(zip_path).read_bytes())==origin['zip_sha256']
    pdf=Path(pdf_path).read_bytes();assert sha(pdf)==origin['pdf_sha256']
    with zipfile.ZipFile(zip_path) as z:
        members={n:z.read(n) for n in z.namelist() if not n.endswith('/')}
    # Accommodate a containing folder without weakening filename checks.
    prefix=next(n[:-len('SHA256SUMS.txt')] for n in members if n.endswith('SHA256SUMS.txt'))
    members={n[len(prefix):]:b for n,b in members.items()}
    lines=members['SHA256SUMS.txt'].decode().splitlines()
    listed=set()
    for line in lines:
        digest,name=line.split('  ',1);assert sha(members[name])==digest;listed.add(name)
    assert listed==set(members)-{'SHA256SUMS.txt'} and len(listed)==59
    assert members['GST_v3.29_EN.pdf']==pdf
    for name,digest in origin['files'].items():assert sha(members[name])==digest
    print('PASS v3.29 source ZIP and PDF identities, 60 files and 59 manifest entries')
    print('PASS standalone/source PDF byte equality and all eight inherited file digests')


if __name__=='__main__':check(*sys.argv[1:])
