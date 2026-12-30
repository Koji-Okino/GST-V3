"""Shared checks used by replay, documents and the in-memory mutation tests."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=47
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
    assert [j for s,j in jp]==list(map(str,range(1,45))) and len(en)==44
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='eeb6a3c276522745ddef760606b56c3da84febd3bc9031a6f29cc783f586b6af', 'display digest'
    other='\\\\\\[(.*?)\\\\\\]'
    blocks=re.findall(other,tex,re.S)
    assert len(blocks)==5 and normalized(blocks)==normalized(re.findall(other,ja,re.S))
    assert sha256(normalized(blocks)).hexdigest()=='b74b1e38716a2e91263654b69fe58d66d6e18c0b12c0b0a857ea64de3a17654a'
    return en
