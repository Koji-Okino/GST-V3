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
assert head=="""Version: v3.173
Publication date: 2026-12-29
Resource type: Preprint
DOI: 10.5281/zenodo.25707361
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25707341','25707328','25687394','25687292','25658278']
assert len(refs)==5
for i,(ref,v,id0) in enumerate(zip(refs,[172,171,170,166,163],records),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0
assert len(ja.splitlines())==739
assert len(re.findall(r'^\\sect\{',tex,re.M))==5
assert re.findall(r'^## (\d+)',ja,re.M)==list('12345')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('12345')
assert re.findall(r'^\*\*\u5b9a\u7406(\d+)\*\*',ja,re.M)==list('12345')
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==58 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,59)]
assert all(line.count('$')%2==0 for line in ja.splitlines())
for s in (tex,ja,meta,readme):
    assert all(ord(c)>=32 or c=='\n' for c in s)
print("Five sections, five theorems, 58 paired displays, 739 Japanese lines and five references.")
hashes={
'five172.tsv':'16d5aaf69871934ad08ee2af9f3002075b825628c13bcdccb4fa70a85086d3c1',
'minimum163.txt':'ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e'}
assert {p.name:digest(p) for p in (base/'data').iterdir()}==hashes
assert '\u7814\u7a76\u521d\u7a3f' not in ja and ja.startswith('# GST v3.173\u3000') and '0009-0003-9273-9813' in ja and '10.5281/zenodo.25707361' in ja
assert 'GST_v3.173_distribution.zip' in readme
assert 'GST_v3.173_EN.pdf' in readme
old=table('data/five172.tsv')
rows=table('results/five173.tsv')
assert len(old)==len(rows)==5166
assert len({r['profile'] for r in rows})==196
assert len({(r['profile'],r['observed']) for r in rows})==len(rows)
small={r.split()[0] for r in read('data/minimum163.txt').splitlines()}
assert len(small)==14
counts=Counter()
mincounts=Counter()
moves=Counter()
for u,v in zip(old,rows):
    assert all(u[x]==v[x] for x in ('profile','observed','bound172'))
    a,b=int(v['bound172']),int(v['bound173'])
    assert b<=a
    h=sum(c>='2' for c in u['profile'])
    counts[h,b]+=1
    if a!=b:
        assert h==7 and v['method'] in ('line','disjoint','triple')
        moves[a,b]+=1
    else:
        assert v['method']=='-'
    if u['profile'] in small:
        assert a==b
        mincounts[b]+=1
assert mincounts=={1:183,2:39,4:562}
assert sum(moves.values())==1278 and moves[11,7]==58
for h in (7,8,9):
    q=[counts[h,k] for k in (1,2,4,5,6,7,8,9)]
    assert '&'.join(map(str,[h,*q])) in eq[28]
for a in (6,8,10,11):
    assert '&'.join(map(str,[a]+[moves[a,b] for b in (4,5,7,9)])) in eq[44]
assert '1135&404&2233&411&680&183&106&14' in eq[28]
low=table('results/low173.tsv')
assert len(low)==76 and len({(r['g'],r['n'],r['profile']) for r in low})==76
lines=read('results/low173.log').splitlines()[1:-1]
inverse=read('results/inverse173.log').splitlines()[:-1]
assert len(lines)==len(inverse)==19
for line,other in zip(lines,inverse):
    t=line.split()
    assert t[:3]+t[5:9]==other.split()
    assert '&'.join(t[:3]+t[5:]) in eq[23]
    assert sum([r[x] for x in ('g','n','A')]==t[:3] for r in low)==int(t[8])
assert Counter((r['g'],r['n']) for r in low)=={
    ('4','4'):3,('4','7'):7,('4','10'):4,('5','5'):13,('5','8'):13,('5','11'):36}
assert r'\frac{7-2o_s-2\#(J\cap O)}{\sum_{i\in J\setminus L}j_i}' in eq[36]
assert r'2\#(J\cap O)' in eq[32]
assert r'\Delta_p=(e-1)(m-1)' in eq[51]
assert r'\Delta_p-m' in eq[52]
for formula in [r'w_{ij}+a_i+a_j\le\left\lfloor(3n-d)/2\right\rfloor',r'8g-11W',r'11\mid g',r'6+u\le9<\deg D']:
    assert formula in tex and formula in ja
assert 'DRAFT' not in tex and 'draft' not in readme
witnesses=table('results/witnesses173.tsv')
assert Counter(w['method'] for w in witnesses)=={'triple':11,'disjoint':3}
assert [(w['profile'],w['observed'],w['method']) for w in witnesses]==[
    (w['profile'],w['observed'],w['method']) for w in rows if w['bound173']=='9']
assert '4&5&6&5&4' in eq[57] and '5&7&8&7&6' in eq[57]
print('Two inherited inputs, 19 tests, 76 profiles, 5166 choices and 784 minimum cases verified.')

def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==37
        assert [e[2] for e in pdf.get_toc()]==[2,9,18,27,36]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25707361'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25707361']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.173' in v and 'PREPRINT' in v and '29 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert 'Pairdegreebound.' in dense(pages[11])
        assert '8g' in pages[7] and '11W' in pages[7]
        assert 'witnesses173.tsv' in pages[25]
        assert all('DRAFT' not in page for page in pages)
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==352
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,59)))
        assert [line.strip() for line in pages[-2].splitlines() if 'replay.py' in line]==['python -B code/replay.py --full']
        for i,j in enumerate([2,9,18,27,30],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        links=[(p.number,x['uri'],tuple(x['from'])) for p in pdf for x in p.get_links() if 'uri' in x]
        assert len(links)==7
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100,200)])
                for p in pdf]
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument('--strict',action='store_true')
parser.add_argument('builds',type=Path,nargs='*')
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error('--strict requires a fresh PDF build')
main=base/'GST_v3.173_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='4d484dd4c442a31faad3f6ebd8a313abd207a752803d99aecc42d70d7b4bd6fb'
assert '73fa91e062bbdad18f535b701ee79adc99e03c7fce6d958f168548850b809e13' in readme
orig=inspect(main)
print('37 pages, 58 equation numbers, 352 parenthesis pairs, links and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text, links or pixels differ: '+str(path)
    print('All 37 pages agree in links, text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='73fa91e062bbdad18f535b701ee79adc99e03c7fce6d958f168548850b809e13', 'TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File '+str(path)
        print('Two-pass build hash matches.')
