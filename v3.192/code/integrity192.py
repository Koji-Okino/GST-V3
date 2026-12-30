"""Shared checks used by replay, documents and the in-memory mutation tests."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=42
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
    assert [j for s,j in jp]==list(map(str,range(1,61))) and len(en)==60
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='45792c98434e6b5f7a5ecad4121bede74ad57f568e42fc67939c22d9102c2d0e', 'display digest'
    other='\\\\\\[(.*?)\\\\\\]'
    blocks=re.findall(other,tex,re.S)
    assert len(blocks)==6 and normalized(blocks)==normalized(re.findall(other,ja,re.S))
    assert sha256(normalized(blocks)).hexdigest()=='ae424e70c0f05c74e25772a28ad606756602527e26e247740e7c66a402cd4cc3'
    return en
