"""Match the two proofs to one another and the archived mathematical tables."""
import limit
from pathlib import Path
import re,json
from collections import Counter
from math import prod
from crosscheck121 import get
from affine123 import twice,plane
root=Path(__file__).resolve().parents[1]
def read(name):return (root/name).read_text(encoding='utf8')
src=read('paper.tex')
jp=read('PROOF_ja.md')
zen=read('ZENODO.md')
assert zen.startswith('''Version: v3.123
Publication date: 2026-12-23
Resource type: Preprint
DOI: 10.5281/zenodo.25530280
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813

''')
assert re.findall('^## (.*)$',zen,re.M)==['Title','Description','Keywords','References']
_,title,desc,keys,refs=map(str.strip,re.split(r'^## .*\n',zen,flags=re.M))
assert 'pdftitle={'+title+'}' in src and 'pdfkeywords={'+keys+'}' in src
assert desc==src.split(r'\subhead{Abstract}')[1].split(r'\subhead{Comparison')[0].strip()
assert len(refs.splitlines())==4
for k,line in enumerate(refs.splitlines(),1):
    s,doi=line.split(' DOI ')
    assert s.startswith(f'{k}. Okino, K. (2026). ') and line in jp
    assert s[3:]+r' \bref{'+doi+'}' in src
assert src.count(r'\sect{')==6 and len(re.findall(r'^## [1-6]',jp,re.M))==6
assert re.findall(r'\\key\{Theorem (\d+)\.',src)==list('12345')
assert src.count(r'\key{Corollary.}')==1
ds=re.findall(r'\\\[\n(.*?)\n\\\]',src,re.S)
assert ds==re.findall(r'\$\$\n(.*?)\n\$\$',jp,re.S)
assert len(ds)==65 and all(t.endswith(r'\tag{'+str(k)+'}') for k,t in enumerate(ds,1))
assert r'\deg C&1&1&2&1&2&2&2&1&2&1&2&2' in ds[1]
# Compare the displayed factor with a separate gap count on the seed data.
from math import comb
seeds=[line.split()[2] for line in read('data/orbits.tsv').splitlines()[1:]]
assert len(seeds)==14
assert r'4\binom a2 n(n+1)=48\,120,' in ds[18]
# Two distinct gaps in either order, or one common gap in either order.
assert sum(4*comb(len(set('FHIJLNO')-set(w.upper())),2)*
           (2*comb(len(w),2)+2*len(w)) for w in seeds)==48120
for k,(i,w,d) in enumerate(get('remaining122'),1):
    assert str(k)+'&'+str(i)+r'&\mathtt{'+w+'}&'+d in ds[2]
for n,mat in [(50,twice),(52,plane)]:
    s=ds[n-1].split(r'\begin{pmatrix}')[1].split(r'\end{pmatrix}')[0]
    assert [[int(v) for v in r.split('&')] for r in s.split('\\\\')]==mat
ls=get('remaining123')
for col in [0,2]:
    a=sorted(Counter(r[col] for r in ls).items())
    for start in range(0,len(a),8):
        for row in zip(*a[start:start+8]):
            assert '&'+'&'.join(map(str,row)) in ds[29]
size=450
allv=[]
for nm,label in zip(['ratio','shared','ptolemy','pairs'],['one','all','four','bilinear']):
    f=get(nm+'123')
    size-=len(f)
    v=[abs(y) for *_,cc in f for _,y in cc]
    assert f'&{len(f)}&{len(v)}&{size}' in ds[28]
    allv+=v
assert size==83 and len(allv)==10155 and max(allv)==1520858592354339
assert get('ratio123')[0]==['AGNNkbfHM','FH',1,4,[[9,1],[15,1],[16,1],[17,1],[19,-1],[20,-1]]]
assert '9,15,16,17' in src and '9,15,16,17' in jp
print('Matched 65 numbered equations, 6 sections, 5 theorems, 1 corollary and 4 references.')
print('Checked the input words, both matrices, the ratio example, the certificate counts and the final table.')
print('New identities 367, nonzero weights',len(allv),'maximum magnitude',max(allv))
