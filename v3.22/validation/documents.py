"""Check table cells and bibliographic strings without additional packages."""
from pathlib import Path
from collections import Counter
from math import prod
import json, re, resource
if not __debug__: raise RuntimeError("Enable assertions")
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
root=Path(__file__).resolve().parents[1]
def read(p): return (root/p).read_text(encoding='utf-8')
def data(p): return json.loads(read(p))
def clean(s): return re.sub(r'[\s$]','',s)
def fmt(s):
    if isinstance(s,(list,tuple)): return ','.join(map(str,s))
    if type(s)==int:return f'{s:,}'
    return str(s)

tex=read('paper.tex')
ja=read('PROOF_ja.md')
z=read('ZENODO.md')
en=[]
for t in re.findall(r'\\toprule\n(.*?)\\bottomrule',tex,re.S):
    rows=t.split(r'\midrule')[1].strip().split(r'\\')
    en.append([[clean(x) for x in row.split('&')] for row in rows if row.strip()])
jp=[]
for t in re.findall(r'(?:^\|.*\|\n)+',ja,re.M):
    jp.append([[clean(x) for x in row[1:-1].split('|')] for row in t.splitlines()[2:]])
assert len(en)==len(jp)==9
translate={'全桁一致':'Allfourequal','両値あり':'Bothbitspresent','全下端':'All','縮約済み':'Reduced'}
for i,(a,b) in enumerate(zip(en,jp,strict=True)):
    for x,y in zip(a,b,strict=True):
        assert x==[translate.get(v,v) for v in y],(i,x,y)
assert list(map(len,en))==[2,2,9,4,10,17,4,3,3]
print('PASS 9 bilingual tables and',sum(map(len,en)),'data rows')
doc=read('README.md')
v={k:data('data/'+k+'.json') for k in ('II','III')}
a=v['III']['proof']
base=[data('parent/data/bounds.json')['sources']['I']['cross']+70]+[v[k]['source']['base'] for k in ('II','III')]
assert base==[1584,1317,1168]
for t,row in enumerate(en[0]):assert row[1:]==[fmt(s+1-t) for s in base]
for x in en[1]:
    s=v[x[0]]['source']
    assert x[1:]==[fmt(sum(s['heights'])),fmt(s['cross']),fmt(s['other']),fmt(v[x[0]]['proof']['rival'][-1]),r'16+\epsilon']
assert [r for r in v['II']['source']['columns'] if r[0]!=9]==v['III']['source']['columns']
assert en[2]==[[fmt(x) for x in row] for row in v['II']['source']['columns']]
for i,row in enumerate(en[3]):
    neigh=sorted(set('ABCD'[y] for pair in a['links'].values() if i in pair for y in pair if y!=i))
    assert row==['ABCD'[i],*map(fmt,a['components'][i]),','.join(neigh)]
seen=[]
for x in en[4]:
    for i in x[0].split(','):
        r=a['prices'][i]
        assert x[1:]==list(map(str,[r['r'],r['c'],r['row'],len(r['cert'])]))
        seen.append(i)
assert sorted(seen)==sorted(a['prices'])
assert en[5]==[list(map(str,row)) for row in a['pairs']]
for name,t in [('II',18),('III',33)]:
    assert max(row[-1] for row in v[name]['proof']['pairs'])==t
    for r in v[name]['backgrounds']:
        assert r['minimum']==t and sum(r['counts'])==r['total']
for name,group,*counts in en[6]:
    b=v[name]['backgrounds'][{'All':0,'Reduced':1}[group]]
    assert counts==list(map(fmt,b['counts']+[b['total']]))
var={r['row']:len(r['options']) for r in data('parent/data/catalogue.json')['variables']}
ids=sorted(map(int,a['links']))
radices=[var[k] for k in ids]
N=prod(var.values())
assert N==4458050224128 and prod(radices)==a['assignment_count']==16384
for numbers in (ids,radices):
    assert all('('+fmt(numbers)+')' in s for s in (ja,tex))
    phrase=', '.join(map(str,numbers[:-1]))+' and '+str(numbers[-1])
    assert phrase in doc
ct=Counter()
for i,line in enumerate(read('data/scan.txt').splitlines()):
    j,d,*q=map(int,line.split())
    assert i==j and d==max(q) and len(q)==6
    ct[d,q[-1]]+=1
assert sum(ct.values())==16384
assert en[7]==[[str(i),str(j),fmt(n),fmt(n*(N//16384))] for (i,j),n in sorted(ct.items())]
for row in en[8]:
    f=int(row[1])
    m=data(f'examples/floor{f}_moves.json')
    assert row==list(map(fmt,[41+f,f,m['swaps'],m['bridges'],m['upper'],1167-m['upper']]))
print('PASS data, rule options, exceptional pairs, background totals, scan and distance tables')
refs=z.split('## References\n\n')[1].strip()
assert refs==ja.split('## ')[-1].split('\n',1)[1].strip() and len(refs.splitlines())==6
for i,row in enumerate(refs.splitlines(),1):
    x,y=row.split('. ',1)[1].split(' DOI ')
    assert f'[{i}] '+x.replace('—','---')+r' \bref{'+y+'}' in tex
for field,key in [('Title','pdftitle'),('Keywords','pdfkeywords')]:
    assert key+'={'+z.split('## '+field+'\n\n')[1].split('\n')[0]+'}' in tex
for s in (z,ja,tex,doc):
    assert '10.5281/zenodo.25124176' in s and '0009-0003-9273-9813' in s
for s in (z,ja,tex):
    for n in (1169,1168,4660292554,15912,16384,1167,1126,1086):
        assert fmt(n) in s.replace('{,}',',')
assert len(re.findall(r'^\d\. \*\*',read('REVIEW.md'),re.M))==8
print('PASS title, keywords, DOI, ORCID, 6 references, headline values and 8 review items')
import shlex, subprocess
cmds=[x for x in doc.splitlines() if x.startswith(('python3 -B parent/code/transform.py','python3 -B code/marker.py'))]
tags=['standard','mixed','ones','floor9','floor8','floor7']
for tag,cmd in zip(tags,cmds,strict=True):
    x=json.loads(subprocess.check_output(shlex.split(cmd),cwd=root))
    m=data('examples/'+tag+'_moves.json')
    if tag.startswith('floor'):
        assert x['weighted_cost']==m['weighted_distance']==m['upper']-780
        assert x['trace']==m['trace'] and x['crossings']==int(tag[-1])
    else:assert m==x
print('PASS 3 full transformations and 3 marked routes from README')
