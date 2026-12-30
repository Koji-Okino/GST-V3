"""Shared checks used by replay, documents and the in-memory mutation tests."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=64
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
    assert [j for s,j in jp]==list(map(str,range(1,67))) and len(en)==66
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='4daed0bed263430eb43c7c455d54a62451d3d4cb77474a39ff2edf3ad138122d', 'display digest'
    return en
