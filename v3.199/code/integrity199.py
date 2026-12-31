"""Reconstruct the manifest in sorted order and verify the numbered equations."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=44
EN=r'\\begin\{equation\}(.*?)\\end\{equation\}'
JA=r'\$\$(.*?)\\tag\{(\d+)\}\s*\$\$'
def inventory(files):
    assert len(files)==COUNT and MANIFEST in files, 'unexpected inventory'
    sums=''.join(sha256(files[n]).hexdigest()+'  '+n+'\n'
                 for n in sorted(files) if n!=MANIFEST)
    assert files[MANIFEST]==sums.encode('utf8'), 'manifest mismatch'
    h=sha256()
    for i in range(4):
        h.update(files['data/eleven'+str(i)+'.tsv'])
    assert h.hexdigest()=='d9321c0b820379d3c2d7ad01f838eabe441758d9034451061b0bcdc0cd70dd17'
def equations(tex,ja):
    en=re.findall(EN,tex,re.S)
    jp=re.findall(JA,ja,re.S)
    assert [j for s,j in jp]==list(map(str,range(1,56))) and len(en)==55
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='25fb592746a02e336e88094097cc43f5ce0e25d0fc69282c85deeab9433ad894', 'display digest'
    assert r"\[" not in tex and r"\[" not in ja
    return en
