"""Shared checks used by replay, documents and the in-memory mutation tests."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=38
EN=r'\\begin\{equation\}(.*?)\\end\{equation\}'
JA=r'\$\$(.*?)\\tag\{(\d+)\}\s*\$\$'

def inventory(files):
    assert len(files)==COUNT and MANIFEST in files, 'unexpected inventory'
    sums=''.join(sha256(files[n]).hexdigest()+'  '+n+'\n'
                 for n in sorted(files) if n!=MANIFEST)
    assert files[MANIFEST]==sums.encode('utf8'), 'manifest mismatch'

def equations(tex,ja):
    en=re.findall(EN,tex,re.S)
    jp=re.findall(JA,ja,re.S)
    assert [j for s,j in jp]==list(map(str,range(1,37))) and len(en)==36
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='fd118f31c7a2267bbc2c27a441a600865ec2efd8c40cc9b3439bc0bb15a39eae', 'display digest'
    other='\\\\\\[(.*?)\\\\\\]'
    blocks=re.findall(other,tex,re.S)
    assert len(blocks)==5 and normalized(blocks)==normalized(re.findall(other,ja,re.S))
    assert sha256(normalized(blocks)).hexdigest()=='4556ecab29d9a63b79d14014643318193141de9d26785540cc5931dfc45554e0'
    return en
