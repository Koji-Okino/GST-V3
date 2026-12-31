"""Shared checks used by replay, documents and the in-memory mutation tests."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=43
EN=r'\\begin\{equation\}(.*?)\\end\{equation\}'
JA=r'\$\$(.*?)\\tag\{(\d+)\}\s*\$\$'

HEADERS = {
    "data/gap190.tsv": b"n\tA\tE\tprofile\tstatus\tedges",
    "data/remaining193.tsv": b"e\tm\tq\ti\tj\tr\tk",
    "data/remaining194.tsv": b"e\tm\tq\ti\tj\tr\tk",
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
    assert [j for s,j in jp]==list(map(str,range(1,77))) and len(en)==76
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='6634d2b8ef66028512250300d8c2ce23dd13dff43633bdefb3532594be0dfcf9', 'display digest'
    assert r"\[" not in tex and r"\[" not in ja
    for source in (tex,ja):
        assert source.count(r"$(L_h-L_i)E-z(L_h+L_i)O$")==1, "sign before (66)"
    return en
