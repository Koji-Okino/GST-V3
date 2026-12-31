"""Compare each mathematical table with the Japanese text and the underlying data."""
from pathlib import Path
from collections import Counter
import json,re
if not __debug__:raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parents[1]
def text(n):return (root/n).read_text(encoding='utf-8')
def read(n):return json.loads(text('data/'+n+'.json'))
tex,ja,meta=map(text,['paper.tex','PROOF_ja.md','ZENODO.md'])
def plain(s):
    return re.sub(r'\s+','',s.translate(str.maketrans('','',chr(96)+'{}$')).replace('\\ ','').replace('–','--').replace('全て','All').replace('縮約済み','Reduced'))
eng=[]
for block in re.findall(r'\\begin\{tabular\}.*?\\midrule(.*?)\\bottomrule',tex,re.S):
    eng.append([[plain(x) for x in row.split('&')] for row in block.replace(r'\midrule','').split(r'\\') if row.strip()])
jpn=[]
for block in ja.split('\n\n'):
    if block.startswith('|'):
        jpn.append([[plain(x) for x in line.strip('|').split('|')] for line in block.splitlines()[2:]])
assert [len(t) for t in eng]==[4,10,13,2,4,6] and eng==jpn
print('PASS bilingual tables',len(eng),'rows',sum(map(len,eng)))
pos=read('position7');focal=read('focal');backgrounds=read('backgrounds')
for h,row in enumerate(eng[0],4):
    rr=[x for x in pos if x['height']==h]
    for x in rr:
        assert row==[str(h),str(len(rr)),str(x['n']),str(x['long']),','.join(f'({d},{e}):{v:,}' for d,e,v in x['histogram'])]
assert eng[1]==[[str(i),','.join(map(str,p)),str(len(p)-1)] for i,p in enumerate(focal['paths'])]
out=[]
for z,t in enumerate(focal['digits']):
    for c in t['maxima']:
        a,b=c['first'],c['last']
        out.append([str(z),str(a) if a==b else f'{a}--{b}',str(c['offset']),','.join(f'{i}{j}' for i,j in c['pairs'])])
assert out==eng[2]
# Identify every witness for the undominated (5,5) value.
assert [v['pair'] for v in focal['digits'][1]['pairs'] if (v['d'],v['r'])==(5,5)]==[[0,4],[0,6]]
row06=next(v for v in focal['digits'][1]['pairs'] if v['pair']==[0,6])
assert (row06['terminal'],row06['d'],row06['r'])==(5,5,5)
assert [focal['digits'][1]['walks'][j]['walk'] for j in row06['walk_ids']]==[[0,1,2,8,5],[6,5]]
for s in (tex,ja):
    assert '4+1=r(0,6)' in s
    assert r'\left\lfloor\frac{2T-7}{2}\right\rfloor=T-4' in s
    assert all(t in s for t in ('(0,4)','(0,6)','(5,5)','564','94','93','95'))
for s in (tex,ja,meta,text('REVIEW.md'),text('README.md')):
    assert 'draft' not in s.lower() and '初稿' not in s
assert 'PREPRINT' in tex and 'GST_v3.24_EN.pdf' in text('README.md')
print('PASS both (5,5) witnesses, floor at full height and release labels')
hist=Counter(line.split()[-2] for line in text('parent/data/census.txt').splitlines())
assert sum(hist.values())==16384 and len(hist)==6
assert {row[i]:int(row[i+1].replace(',','')) for row in eng[3] for i in (0,2,4)}==dict(hist)
assert eng[4]==[[name,kind]+[f"{backgrounds[name+'_'+kind.lower()][k]:,}" for k in ('all','strict','added')] for name in ('II','III') for kind in ('All','Reduced')]
ends=[]
for x,y,z,c in eng[5]:
    if x:h=int(x);N=z;C=c
    else:assert not z and not c
    for u,v in re.findall(r'\((\d+),(\d+)\)',y):
        key=[int(u),int(v)]
        r=next(a for a in pos if a['ends']==key)
        assert [h,N,C]==[r['height'],f"{r['assignments']:,}",f"{r['candidates']:,}"]
        ends.append(key)
assert ends==[q['ends'] for q in pos]
for key in ('both_behaviors','only_00'):
    val=f"{backgrounds['II_all'][key]:,}"
    assert val in ja and val in plain(tex)
for num in ['124,200','1,980','19,909,978','4,458,050,224,128','16,384']:
    assert num in ja and num in plain(tex)
print('PASS position 7, local paths, maximizing pairs, six patterns and background counts')
assert tex.count(r'\begin{tikzpicture}')==3 and tex.count(r'\sect{')==10
for z in (0,1):
    E=set(map(tuple,focal['digits'][z]['edges']))
    forced=next(x for x in tex.splitlines() if x.startswith(r'\foreach \i/\j in'))
    shared={(int(x),int(y)) for x,y in re.findall(r'(\d)/(\d)',forced)}
    fig1=tex.split(r'\ifnum\bit=0')[1].split(r'\fi')[0].split(r'\else')[z]
    added=[int(i) for i in re.findall(r'\(p(\d)\)',fig1)]
    assert E==shared|{tuple(sorted(t)) for t in zip(added[::2],added[1::2])}
    assert any(k=={'walk':([0,1,2,8,5] if z else [0,1,2,5]),'vector':[3,3,2,1,0,1,2,3]} for k in focal['digits'][z]['walks'])
a=read('height9')
assert a['Fstar']==32
for row in a['cases']:
    k=row['a'];x=len(row['long'])-32;y=len(row['short'])-32
    assert (x,y)==(61+k,62)
    if k:assert f'/{k}/{x}/' in tex
assert len(re.findall(r'(?m)^## [1-9]\d*　',ja))==10
print('PASS Figure 1 edges, central walk, Figure 3 route costs and section counts')
def field(key):return meta.split('## '+key+'\n\n')[1].split('\n\n')[0].strip()
refs=field('References').splitlines()
assert len(refs)==8 and ja.split('## 参考文献\n\n')[-1].strip().splitlines()==refs
for i,ref in enumerate(refs,1):
    s='['+str(i)+'] '+ref.split('. ',1)[1].replace('—','---')
    assert re.sub(r'DOI (10\.5281/zenodo\.\d+)',r'\\bref{\1}',s) in tex
assert 'pdftitle={'+field('Title')+'}' in tex and 'pdfkeywords={'+field('Keywords')+'}' in tex
assert field('Version')=='v3.24' and field('Date')=='2026-12-13'
assert field('DOI')=='10.5281/zenodo.25125048' and all(field('DOI') in x for x in [ja,tex,text('README.md'),text('REVIEW.md')])
assert [x.strip() for x in field('Creator').splitlines()]==['Okino, Koji','SD Lab LLC','ORCID 0009-0003-9273-9813']
assert all('0009-0003-9273-9813' in x for x in [tex,ja])
import description
description.verify(meta.split('## Description\n\n')[1].split('## Keywords')[0])
print('PASS title, creator, DOI, keywords, 8 references and 5 description paragraphs')
