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
for i,(a,b) in enumerate(zip(en,jp,strict=True)):
    for x,y in zip(a,b,strict=True):
        shift=int(i in (0,8))
        assert x[shift:]==y[shift:],(i,x,y)
print('PASS 9 tables and',sum(map(len,en)),'data rows, excluding translated labels')

catalogue=data('data/catalogue.json')
book=data('parent/data/bridges.json')
bounds=data('data/bounds.json')
critical=data('data/critical.json')
grades=data('data/graded.json')
variables={x['row']:x['options'] for x in catalogue['variables']}
N=prod(map(len,variables.values()))
assert N==catalogue['systems']==2**23*3**12
assert [r[1:] for r in en[0]]==[[fmt(1585),fmt(N//8)],[fmt(1584),fmt(N*7//8)]]
sizes=Counter(r['size'] for r in book)
assert len(sizes)==len(en[1])
for s,n,counts,k in en[1]:
    pair=sorted(map(int,counts.split(',')))
    assert sizes[int(s)]==int(n) and prod(pair)==int(k)
    assert all(sorted(x['chain_counts'])==pair for x in book if x['size']==int(s))
assert list(map(lambda r:int(r[0]),en[2]))==catalogue['core']==critical['rules']
for i,f,a,b in en[2]:
    for paths,target in zip(variables[int(i)],[a,b],strict=True):
        assert sorted(map(fmt,paths))==sorted([f,target])
for x,r in zip(en[3],bounds['caps'],strict=True):
    assert x==list(map(fmt,[r['id'],r['root'],r['height'],r['upper'],[u for u,v in r['high']]]))
for x in en[4]:
    src=bounds['sources'][x[0]]
    assert x[1:]==[fmt(src[k]) for k in ('length','cross','local_bound','upper','deficient')]
assert en[5]==[[k,label,fmt(v)] for (k,v),label in zip(critical['paths'].items(),'ABC',strict=True)]
assert len(critical['patterns'])==16
for p in critical['patterns']:
    flag=len(set(p['bits']))==1
    assert p['long']==16+flag and p['mixed_bound']==15 and p['short']==9
    assert p['witnesses']==[194 if p['bits']=='1111' else 164,284]
    assert p['entry_minima']==[[6]*4]*2
s=bounds['sources']['I']
for x,i,j in zip(en[6],s['positions'],s['caps'],strict=True):
    cap=bounds['caps'][j]
    if i==7:
        d,ends=r'16+\epsilon',[302]
    else:
        d=max(y for u,y in cap['high'])
        ends=[u for u,y in cap['high'] if y==d]
    assert x==list(map(fmt,[i,cap['root'],cap['height'],d,ends]))
cases={tuple(z['pair']):z for z in grades['cases'] if len(z['bits'])>1}
assert len(cases)==len(en[7])==9
for w,u,bits,c,m in en[7]:
    record=cases.pop((int(w),int(u)))
    assert fmt(record['bits'])==bits
    d=record['diameters']
    assert d[0]==d[-1]==int(c) and set(d[1:-1])=={int(m)}
for i,g in enumerate(('all','terminal'),1):
    p=grades['populations'][g]
    assert [r[i] for r in en[8]]==list(map(fmt,[p['total']//p['per_interval'],p['per_interval'],p['total'],p['sensitive']]))
assert N//32==grades['optima']['all'] and N//4==grades['optima']['terminal']
assert [w['word'] for w in grades['patterns'] if w['all']==9]==['010101','101010']
print('PASS table values against catalogue, components, bounds, critical and graded data')

refs=z.split('## References\n\n')[1].strip()
assert refs==ja.split('## ')[-1].split('\n',1)[1].strip()
assert len(refs.splitlines())==5
for i,row in enumerate(refs.splitlines(),1):
    a,b=row.split('. ',1)[1].split(' DOI ')
    assert f'[{i}] '+a.replace('—','---')+r' \bref{'+b+'}' in tex
for field,key in [('Title','pdftitle'),('Keywords','pdfkeywords')]:
    assert key+'={'+z.split('## '+field+'\n\n')[1].split('\n')[0]+'}' in tex
for x in (z,ja,tex):
    assert '10.5281/zenodo.25124158' in x and '0009-0003-9273-9813' in x
    for v in [N*7//8,N//32,grades['populations']['all']['total']]:
        assert fmt(v) in x.replace('{,}',',')
assert len(re.findall(r'^\d\. \*\*',read('REVIEW.md'),re.M))==8
print('PASS title, keywords, DOI, ORCID, 5 references, selected headline totals and 8 review items')
