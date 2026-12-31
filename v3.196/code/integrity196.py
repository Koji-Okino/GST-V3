"""Shared checks used by replay, documents and the in-memory mutation tests."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=39
EN=r'\\begin\{equation\}(.*?)\\end\{equation\}'
JA=r'\$\$(.*?)\\tag\{(\d+)\}\s*\$\$'

HEADERS = {
    "data/cert8.tsv": b"e\tm\tq\ti\tj\tr\tk\tmask\tdet1000000007\tdet998244353"
}

def check_headers(files):
    for name, header in HEADERS.items():
        assert files[name].partition(b"\n")[0] == header, "table header: " + name

def inventory(files):
    assert len(files)==COUNT and MANIFEST in files, 'unexpected inventory'
    sums=''.join(sha256(files[n]).hexdigest()+'  '+n+'\n'
                 for n in sorted(files) if n!=MANIFEST)
    assert files[MANIFEST]==sums.encode('utf8'), 'manifest mismatch'
    check_headers(files)

def equations(tex,ja):
    en=re.findall(EN,tex,re.S)
    jp=re.findall(JA,ja,re.S)
    assert [j for s,j in jp]==list(map(str,range(1,44))) and len(en)==43
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='f6abd9b18092571bb76ef2852ca8793410b673ac845eb2313a33f9516d51d00d', 'display digest'
    assert r"\[" not in tex and r"\[" not in ja
    return en
