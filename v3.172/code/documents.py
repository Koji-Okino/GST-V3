"""Distribution checks, with optional comparison against fresh TeX builds."""
import limit
import argparse, csv, re
from collections import Counter
from pathlib import Path
from hashlib import sha256
import pymupdf as fitz

base=Path(__file__).resolve().parents[1]
def read(name):
    return (base/name).read_text(encoding="utf8")
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
def dense(s):
    return "".join(s.split())
def table(p):
    return list(csv.DictReader(read(p).splitlines(),delimiter='\t'))
tex=read('paper.tex')
ja=read('PROOF_ja.md')
meta=read('ZENODO.md')
readme=read('README.md')
assert re.findall(r'^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
head,title,desc,keys,bib=re.split(r'\n\n## [^\n]+\n\n',meta.strip())
assert head=="""Version: v3.172
Publication date: 2026-12-29
Resource type: Preprint
DOI: 10.5281/zenodo.25707341
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25707328','25687394','25687367','25687292']
assert len(refs)==4
for i,(ref,v,id0) in enumerate(zip(refs,[171,170,169,166],records),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0
assert len(ja.splitlines())==644
assert len(re.findall(r'^\\sect\{',tex,re.M))==6
assert re.findall(r'^## (\d+)',ja,re.M)==list('123456')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('12345')
assert re.findall(r'^\*\*\u5b9a\u7406(\d+)\*\*',ja,re.M)==list('12345')
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==62 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,63)]
assert all(line.count('$')%2==0 for line in ja.splitlines())
for s in (tex,ja,meta,readme):
    assert all(ord(c)>=32 or c=='\n' for c in s)
print("Six sections, five theorems, 62 paired displays, 644 Japanese lines and four references.")
hashes={
'five171.tsv':'1e6ada30dbd04921518bf5c35a6d5fb26a95083da109e3b8bd12d0e440c0c55b',
'local171.tsv':'6f431aebc39ebfe4dd1046a8398f2a9aae6457f7e0a5d7190c9bf0a9bd14b896',
'minimum163.txt':'ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e'}
assert {p.name:digest(p) for p in (base/'data').iterdir()}==hashes
old=table('data/five171.tsv')
rows=table('results/five172.tsv')
assert len(old)==len(rows)==5166
assert len({r['profile'] for r in rows})==196
small={r.split()[0] for r in read('data/minimum163.txt').splitlines()}
assert len(small)==14
counts=Counter()
mincounts=Counter()
for u,v in zip(old,rows):
    assert (u['profile'],u['observed'],u['bound'])==(v['profile'],v['observed'],v['bound171'])
    assert int(v['bound172'])<=int(v['bound171'])
    h=sum(c>='2' for c in u['profile'])
    counts[h,int(v['bound172'])]+=1
    if u['profile'] in small:
        mincounts[int(v['bound172'])]+=1
assert mincounts=={1:183,2:39,4:562}
assert sum(v['bound172']!=v['bound171'] for v in rows)==639
for h in (7,8,9):
    q=[counts[h,k] for k in (1,2,4,6,8,10,11)]
    assert '&'.join(map(str,[h,*q,sum(q)])) in eq[46]
assert '1135&404&1563&1358&509&139&58&5166' in eq[46]
for line in read('results/triple172.log').splitlines():
    if line.startswith('1') and ',' in line:
        assert line.replace(' ','&') in eq[61]
charts=table('results/rank172.tsv')
data=table('data/local171.tsv')
assert len(data)==17 and sum(int(r['bound']) for r in data)==3364911391995496947
assert [(r['graph'],r['source_positive']) for r in charts]==[(r['graph'],r['source_positive']) for r in data if r['graph']!='III']
assert len(charts)==11
source={(r['graph'],r['source_positive']):r['positive'] for r in data}
reversed_rows=[]
for c in charts:
    g,key=c['graph'],c['source_positive']
    z,old_sign=c['positive'],source[g,key]
    if z!=old_sign:
        assert z==''.join(str(2-int(x)) for x in old_sign)
        reversed_rows.append(f'| {g} | {key} | {old_sign} | {z} |')
    assert len(set(c['frame']))==3 and all(z[int(t)-1]=='1' for t in c['frame'])
assert len(reversed_rows)==5
assert reversed_rows==[line for line in readme.splitlines() if line.startswith(('| I |','| IV |'))]
assert '\u78ba\u5b9a\u7248' in ja and '0009-0003-9273-9813' in ja
assert 'GST_v3.172_distribution.zip' in readme
assert 'GST_v3.172_EN.pdf' in readme
assert not any('research'+'_'+'draft' in u or '\u7814\u7a76\u521d\u7a3f' in u for u in [tex,ja,meta,readme])
totals=Counter()
for row in charts:
    vals=[row[k] for k in 'positive frame s t d0 d1 M'.split()]
    assert '&'.join(vals) in eq[28]
    assert int(row['bound'])==int(row['d0'])*int(row['d1'])*int(row['M'])**5
    totals[row['graph']]+=int(row['bound'])
assert totals=={'I':38182357819251,'IV':34389231849315}
assert all(str(x) in eq[27] for x in totals.values())
assert str(sum(totals.values())) in desc
print('Three inherited inputs, 5166 rows, 784 minimum cases and eleven chart bounds verified.')

def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==40
        assert [e[2] for e in pdf.get_toc()]==[2,6,17,20,27,39]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25707341'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25707341']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.172' in v and 'PREPRINT' in v and '29 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==215
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,63)))
        assert [line.strip() for line in pages[-2].splitlines() if 'replay.py' in line]==['python -B code/replay.py --full']
        for i,j in enumerate([3,6,17,20,27],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        for i,n in [(6,72571589668566),(15,38182357819251),(15,34389231849315),
                    (16,3364911391995496947),(27,5166),(38,144480)]:
            assert str(n) in dense(pages[i-1])
        return [(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100,200)])
                for p in pdf]
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument('--strict',action='store_true')
parser.add_argument('builds',type=Path,nargs='*')
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error('--strict requires a fresh PDF build')
main=base/'GST_v3.172_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='6829d1160cec617a45371b02d57110e3939e446f7b895838f27db7e93f1514ab'
assert '15af1209eeff6f3c4097561d9bbe6b2468a68682fa99826ad7a28d01fc7c9c8c' in readme
orig=inspect(main)
print('40 pages, 62 equation numbers, 215 parenthesis pairs, links and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text or pixels differ: '+str(path)
    print('All 40 pages agree in text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='15af1209eeff6f3c4097561d9bbe6b2468a68682fa99826ad7a28d01fc7c9c8c', 'TeX hash differs: '+str(path)
        print('Two-pass build hash matches.')
