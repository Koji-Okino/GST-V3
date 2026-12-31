"""Compare both manuscripts and test numeric exhibits against the census."""
from pathlib import Path
import re,json,hashlib
from collections import Counter
from description import verify
if not __debug__:raise RuntimeError('Keep assertions enabled')
root=Path(__file__).resolve().parents[1]
def text(n):return (root/n).read_text(encoding='utf-8')
tex,ja,z=map(text,['paper.tex','PROOF_ja.md','ZENODO.md'])
def md_tables(s):
    for block in re.findall(r'(?:^\|[^\n]*\|\n)+',s,re.M):
        rows=block.splitlines()[2:]
        yield [list(map(str.strip,row[1:-1].split('|'))) for row in rows]
def tt(s):
    for block in re.findall(r'\\begin\{tabular\}(.*?)\\end\{tabular\}',s,re.S):
        t=block.split(r'\midrule',1)[1].replace(r'\midrule','').replace(r'\bottomrule','')
        yield [list(map(str.strip,r.split('&'))) for r in t.split('\\\\') if r.strip()]
def norm(t):
    t=t.replace('\\ ','')
    for a,b in [('証明書数','Certificates'),('割当数','Assignments'),('合計','Total'),('縮約済み','Reduced'),('全体','All'),('→',r'\to')]:
        t=t.replace(a,b)
    return re.sub(r'\\texttt|\\quad|\\textbf|[\s{}$]','',t)
A=list(tt(tex));B=list(md_tables(ja))
assert len(A)==len(B)==11
for a,b in zip(A,B,strict=True):
    for u,v in zip(a,b,strict=True):
        assert [norm(x) for x in u]==[norm(x) for x in v],(u,v)
print('PASS bilingual tables',len(A),'data rows',sum(map(len,A)))
for a,b in [('32 & 34 & 36 & 37 & 38 & 39 & 40','32 | 34 | 36 | 37 | 38 | 39 | 40'),
            ('25 & 26 & 27','25 | 26 | 27')]:
    assert a in tex and b in ja
plans=json.loads(text('data/plans.json'))
large=[p for p in plans if p['m']==4]
assert len(large)==68 and all(set(p['rows'])<={'725','745'} for p in large)
assert [sum(p['cost']==k for p in large) for k in (32,34,36,37,38,39,40)]==list(map(int,B[5][0][1:]))
assert Counter((p['batch'],p['m'],p['ideal']) for p in plans)=={
    ('main',3,'II'):2,('main',4,'III'):68,('main',3,'III'):66,
    ('extra0',3,'III'):5,('extra1',3,'III'):30,('extra2',2,'III'):87}
assert {tuple(d['pair']) for d in large}=={tuple(map(int,g)) for row in B[4] for g in re.findall(r'\((\d+),(\d+)\)',row[1])}
def n(t):return int(t.replace(',',''))
C={s[0]:s for s in map(str.split,text('data/census.txt').splitlines())}
assert len(C)==16384
assert Counter(int(x[6]) for x in C.values())==dict(zip((25,26,27),map(n,B[6][0][1:])))
for code,*r in B[7]:
    word=''.join(r[:5])
    assert C[code][-2:]==[word,r[5]]
    assert sum(x[-2]==word for x in C.values())==n(r[-1])
assert sum(n(r[-1]) for r in B[7])==len(C)
for i,(s,x,y,v) in enumerate(B[8]):
    assert int(s)==(626,631,689,705,718,725,736,745,756)[i]
    assert [j for j in range(9) if x[j]!=y[j]]==[i] and v==C[x][-1]+'→'+C[y][-1]
for t,a,b in B[9]:
    assert n(a)==sum(t=='合計' or row[-1]==t for row in C.values())
    assert n(b)==n(a)*272097792
for name,kind,x,y,t in B[10]:
    obj=json.loads(text('parent/data/'+name+'.json'))['backgrounds'][int(kind=='縮約済み')]
    assert n(x)+n(y)==n(t)
    for k,v in [('graded',x),('split',y)]:
        assert n(v)==sum(h for m,h in obj[k].items() if int(m)>=dict(II=3,III=4)[name])
print('PASS numerical exhibits and nine one-digit changes')
refs=z.split('## References\n\n')[1].strip().splitlines()
assert len(refs)==7 and refs==ja.split('## 参考文献\n\n')[1].strip().splitlines()
for i,r in enumerate(refs,1):
    assert '['+str(i)+'] '+r.split('. ',1)[1].replace(' — ',' --- ').replace('DOI ',r'\bref{')+'}' in tex
for h,k in [('Title','pdftitle'),('Keywords','pdfkeywords')]:
    assert k+'={'+z.split('## '+h+'\n\n')[1].split('\n')[0]+'}' in tex
for d in (tex,ja,z):assert '10.5281/zenodo.25124194' in d
verify(z.split('## Description\n\n')[1].split('\n\n## Keywords')[0])
print('PASS references 7 and frozen Description paragraphs 5')

assert r'\color{ink}PREPRINT' in tex and '確定版' in ja
assert 'RESEARCH DRAFT' not in tex and '研究初稿' not in ja
assert tex.count(r'\begin{tikzpicture}') == 2
assert all(v in tex and v in ja for v in ('118,240','510','35,936','154,686','3,184','16,384'))
assert '42{,}778' in tex and '42{,}778' in ja
assert 'validation/masks.py' in tex and 'validation/masks.py' in ja
# A pair can serve more than one target height. Count records and content separately.
grouped={}
for p in plans:
    k=json.dumps({j:p[j] for j in ('ideal','pair','rows','plans','cost','slope')},sort_keys=True)
    grouped.setdefault(k,[]).append(p['m'])
assert len(grouped)==196 and Counter(tuple(sorted(v)) for v in grouped.values())=={
    (4,):6,(3,4):62,(3,):41,(2,):87}
assert sum(len(p['plans'])*2 for p in plans)==1032
assert sum(p['cost'] for p in plans)==8982
assert '196' in ja and '62' in ja
print('PASS figures 2, preprint status, 258 entries, 196 distinct pairs, 62 reused across heights')
