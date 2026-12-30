"""Shared checks used by replay, documents and the in-memory mutation tests."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=55
EN=r'\\begin\{equation\}(.*?)\\end\{equation\}'
JA=r'\$\$(.*?)\\tag\{(\d+)\}\s*\$\$'

HEADERS = {
    "data/remaining193.tsv": b"e\tm\tq\ti\tj\tr\tk",
    "data/terminal192.tsv": b"e\tm\tq\ti\tj\tr\tk",
    "data/projection193.tsv": b"e\tm\tq\tL\tlow\tdim\trows\trank",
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
    assert [j for s,j in jp]==list(map(str,range(1,49))) and len(en)==48
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='30e217d961f099edc7df5df7d24d8ff97615e07ef5ce3967f207e3051b32783f', 'display digest'
    other='\\\\\\[(.*?)\\\\\\]'
    blocks=re.findall(other,tex,re.S)
    assert len(blocks)==1 and normalized(blocks)==normalized(re.findall(other,ja,re.S))
    assert sha256(normalized(blocks)).hexdigest()=='53946cd4a659b29edf7830766f0619dbd3f57e5849dcbb67157247408ddaeff0'
    return en
