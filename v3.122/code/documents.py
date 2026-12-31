"""Check mathematical displays, three order tables, links and field layout."""
import limit
from pathlib import Path
import re,json
from collections import Counter
root=Path(__file__).resolve().parents[1]
def read(name):
    return (root/name).read_text('utf-8')
def load(name):
    return json.loads(read('data/'+name+'.json'))
en,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
assert meta.startswith("""Version: v3.122
Publication date: 2026-12-23
Resource type: Preprint
DOI: 10.5281/zenodo.25530241
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813

## Title

""")
assert re.findall(r'^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
_,title,desc,keys,refs=re.split('## (?:Title|Description|Keywords|References)\n\n',meta)
title,desc,keys,refs=map(str.strip,(title,desc,keys,refs))
assert title in ja and 'pdftitle={'+title+'}' in en and 'pdfkeywords={'+keys+'}' in en
assert desc.replace('70,204,690',r'$70\,204\,690$') in en
assert refs in ja and len(refs.splitlines())==3
for i,ref in enumerate(refs.splitlines(),1):
    assert ref.startswith(str(i)+'. Okino, K. (2026). Generative Structural Theory v3.'+str(122-i)+' ')
    t,d=ref.split('. ',1)[1].split(' DOI ')
    assert t+r' \bref{'+d+'}' in en
    assert d=='10.5281/zenodo.'+['25507522','25507327','25507250'][i-1]
assert en.count(r'\sect{')==len(re.findall('^## [1-6]　',ja,re.M))==6
for i in range(1,8):
    assert en.count(r'\key{Theorem '+str(i)+'.}')==ja.count('**定理'+str(i)+'.**')==1
D=re.findall(r'\\\[\n(.*?)\n\\\]',en,re.S)
assert D==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert len(D)==74
assert all(s.endswith(r'\tag{'+str(i)+'}') for i,s in enumerate(D,1))
print('Six sections, seven theorems, 74 identical displays, three references, metadata verified.')
def table(num):
    return [tuple(x.strip() for x in line.replace(r'\hline','').split('&')) for line in D[num-1].split(r'\end{array}')[0].split(r'\\') if r'\mathtt{' in line]
def cells(i,w,d):
    return (str(i),r'\mathtt{'+w+'}',d)
cyc=load('cyclic122')
val=load('values122')
left=sorted(load('three_left'))
C,V=[],[]
for i,w,d,leaves in cyc:
    left.remove([i,w,d])
    C.append(cells(i,w,d)+(str(len(leaves)),str(4**len(leaves[0][0]))))
assert [t[:5] for t in table(64)]==C
uses=[int(t[-1]) for t in table(64)]
assert uses==list(map(int,re.findall('using triple products ([0-9]+)',read('results/cyclic122.log'))))
for i,w,d,q,r,leaves in val:
    left.remove([i,w,d])
    n=len(leaves[0][0])
    V.append(cells(i,w,d)+(q+r,str(n),str(len(leaves)),str(2**n)))
assert table(72)==V
assert left==load('remaining122') and len(left)==6
assert table(74)==[cells(*rec) for rec in left]
assert Counter(z[2] for z in left)=={'HJO':3,'HJN':1,'HNO':1,'JNO':1}
for log in ('values122','crossvalues122'):
    assert read('results/'+log+'.log').splitlines()[-6:]==['%d %s %s'%tuple(rec) for rec in left]
print('Order tables (64), (72), (74):',len(C),len(V),len(left),'words verified.')
