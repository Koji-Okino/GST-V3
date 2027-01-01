"""Reconstruct the manifest in sorted order and verify the numbered equations."""
from hashlib import sha256
import re

MANIFEST='SHA256SUMS.txt'
COUNT=39
EN=r'\\begin\{equation\}(.*?)\\end\{equation\}'
JA=r'\$\$(.*?)\\tag\{(\d+)\}\s*\$\$'
def inventory(files):
    assert len(files)==COUNT and MANIFEST in files, 'unexpected inventory'
    sums=''.join(sha256(files[n]).hexdigest()+'  '+n+'\n'
                 for n in sorted(files) if n!=MANIFEST)
    assert files[MANIFEST]==sums.encode('utf8'), 'manifest mismatch'
    assert sha256(files['data/high.tsv']).hexdigest()=='d23a771e8855ca60f1353cc9160e789e054eb41a142734b5fcdf5c59c435034d'
def equations(tex,ja):
    en=re.findall(EN,tex,re.S)
    jp=re.findall(JA,ja,re.S)
    assert [j for s,j in jp]==list(map(str,range(1,59))) and len(en)==58
    def normalized(items):
        return '\n'.join(''.join(s.split()) for s in items).encode('utf8')
    raw=normalized(en)
    assert raw==normalized(s for s,j in jp), 'displays disagree'
    assert sha256(raw).hexdigest()=='dba6d672497e5208c15ace26a3c0bed443e83a8d27cc1e84b41bd0ad6db00a6f', 'display digest'
    assert r"\[" not in tex and r"\[" not in ja
    return en

# Decode both independently generated logs. Every row of the direct
# calculation, including the zero range, must agree with the series.
def example_values(series_log, rank_log):
    import ast
    prefix='direct 7 8 21 Q '
    line,=[s for s in series_log.splitlines() if s.startswith(prefix)]
    pairs=ast.literal_eval(line[len(prefix):])
    assert [w for w,d in pairs]==list(range(20,6,-1)) and all(d>0 for w,d in pairs)
    q=dict(pairs)
    lines=rank_log.splitlines()
    assert len(lines)==35 and lines[0]=='w source derivative centered cokernel'
    for w,record in enumerate(lines[1:33]):
        i,s,r,c,d=map(int,record.split())
        assert i==w and s-r-c==d==q.get(w,0)
        if i==9: assert (s,r,c)==(21,11,9)
        if i==11: assert (s,r,c)==(27,12,13)
    assert sum(q.values())==28 and lines[-1]=='total dimension 28'
    values=tuple(q[i] for i in range(7,21))
    assert lines[-2]=='weights 7..20 '+','.join(map(str,values))
    return values

def check_example(text, values, language):
    doc=''.join(text.split()).replace('$','').replace('−','-')
    start,stop,tail={
        'en':('inweight7.Itsdimensionsinorderthroughweight20are','.Thetotalis28.',
              'Thesimultaneousquotientendsatweight24.'),
        'ja':('余核は重み7から20まで順に','次元である。総次元は28である。',
              '同時商の最高重みは24である。')
    }[language]
    assert doc.count('(M,H,p,q)=(7,8,4,9)')==1
    assert doc.count(start)==1 and doc.count(stop+tail)==1
    actual=doc.split(start,1)[1].split(stop+tail,1)[0]
    assert actual==','.join(map(str,values)), (language,actual[:80])
    assert '21-11-9=1' in doc and '27-12-13=2' in doc
