"""Reconstruct the manifest in sorted order and verify the numbered equations."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=35
EN=r'\\begin\{equation\}(.*?)\\end\{equation\}'
JA=r'\$\$(.*?)\\tag\{(\d+)\}\s*\$\$'
def inventory(files):
    assert len(files)==COUNT and MANIFEST in files, 'unexpected inventory'
    sums=''.join(sha256(files[n]).hexdigest()+'  '+n+'\n'
                 for n in sorted(files) if n!=MANIFEST)
    assert files[MANIFEST]==sums.encode('utf8'), 'manifest mismatch'
    assert sha256(files['data/ten.tsv']).hexdigest()=='95f3d37c248b439541b3ed83a02132f3c097c6063f34157151d370f81c9b2136'
def equations(tex,ja):
    en=re.findall(EN,tex,re.S)
    jp=re.findall(JA,ja,re.S)
    assert [j for s,j in jp]==list(map(str,range(1,53))) and len(en)==52
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='508c6130a819256afa16b563db46980c4b1f0e3606629d54f60f66d9d4964448', 'display digest'
    assert r"\[" not in tex and r"\[" not in ja
    return en
