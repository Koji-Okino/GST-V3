# The Japanese headings below are matched by Unicode code point.
"""Distribution checks, with optional comparison against fresh TeX builds."""
from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import argparse, csv, re
from collections import Counter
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
assert head=="""Version: v3.182
Publication date: 2026-12-30
Resource type: Preprint
DOI: 10.5281/zenodo.25741470
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25721083','25721065','25721042','25716383','25716377','25716318']
assert len(refs)==6
for i,(ref,v,id0) in enumerate(zip(refs,[181,180,179,178,177,176],records,strict=True),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0

assert 'Residual Degree at Least Six' in title and 'eight choices' in desc
assert len(re.findall(r'^\\sect\{',tex,re.M))==3
assert re.findall(r'^## (\d+)',ja,re.M)==list('123')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('123')
assert re.findall(r'^\*\*\u5b9a\u7406(\d+)\*\*',ja,re.M)==list('123')
assert r'\key{Proposition 1.' in tex and '**\u547d\u984c1**' in ja
assert r'\key{Corollary 1.' in tex and '**\u7cfb1**' in ja
assert '10.5281/zenodo.25741470' in ja and '10.5281/zenodo.25741470' in readme
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==42 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,43)]
assert all(line.count('$')%2==0 for line in ja.splitlines())
assert all('SD Lab LLC' in t for t in (tex,ja,meta,readme))
assert all(f'[{i},' in tex for i in range(1,7))
assert 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja
assert 'GST_v3.182_distribution.zip' in readme
assert 'Final distribution' in readme
assert all('a_5=R(4w)>0' in v and r'\mathcal O_{\mathbf P^1,P}/(C)' in v for v in (tex,ja))
assert all(r'(1,-1),(-1,1),(-2,-1)' in v for v in (tex,ja))
assert all(r'q+4\le31' in v for v in (tex,ja))
assert all(v in tex and v in ja and v in readme for v in ['vectors182.py','alternate182.py'])
print('Zenodo fields, authorship, six sources and 42 paired displays verified.')
for name,n in {'gap':453,'boundary':66,'five':5166,'seven':32,'improvements':8,'positive':56}.items():
    t=name+'182.tsv'
    assert len(table('results/'+t))==n
    assert f'| {t} | {n} |' in readme
assert Counter(int(r['bound182']) for r in table('results/five182.tsv'))=={1:1135,2:404,4:2814,5:172,6:609,7:29,8:3}
changes=table('results/improvements182.tsv')
assert [int(r['id']) for r in changes]==[5,6,7,8,11,12,31,33]
def choice(r):
    return '&'.join([r['id'],r['profile'],r['observed'],r['a']+','+r['b']])
assert all(choice(r) in eq[12] for r in changes)
assert '111224422422330' in tex and '111224422422330' in ja
assert '496 exact' in read('results/grid182.log')
assert 'original' in read('code/ranks182.py') and len(read('results/ranks182.log').splitlines())==34
assert '4/4' in read('results/fourth182.log') and '5134' in read('results/seven182.log')
assert 'squared determinant multiplier verified' in read('results/lift182.log')
assert 'After Theorem 1' in read('results/census182.log') and '56 coefficients' in read('results/poles182.log')
assert '16 negative, 480 positive' in read('results/poles182.log')
assert 'Orientation and translation' in read('results/lift182.log')
assert len(read('results/vectors182.log').splitlines())==12
assert '132/132' in read('results/alternate182.log') and '8/8 rank increases' in read('results/alternate182.log')
assert '8 choices and (24) in 3 choices' in read('results/vectors182.log')
F={(int(v['i']),int(v['j'])):v['coefficient'] for v in table('results/positive182.tsv')}
for i in range(14):
    row=[str(i)]+[F.get((i,j),'') for j in range(7)]
    assert ' & '.join(row)+r'\\' in tex and '| '+' | '.join(row)+' |' in ja
print('Coefficient certificate, ID list, six tables and computation logs verified.')
ranges=[(2,6),(7,12),(13,17)]
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==18
        assert [e[2] for e in pdf.get_toc()]==[2,7,13]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25741470'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25741470']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.182' in v and 'PREPRINT' in v and '30 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert 'Residual Degree at Least Six' in pages[0]
        assert all(f'{a}\u2013{b}' in dense(pages[0]) for a,b in ranges)
        for i,j in enumerate([2,7,13],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        assert '111224422422330' in pages[1]
        assert '5134' in pages[9] and 'ranks182.py' in pages[16]
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==357
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,43)))
        assert 'python -B code/replay.py --full' in pages[-1].splitlines()
        assert 'python -B code/replay.py --full' in [v.strip() for v in ja.splitlines()]
        assert all(v in pages[4].splitlines() for v in F.values())
        assert all(choice(r).replace('&','') in dense(pages[6]) for r in changes)
        links=[(p.number,x['uri'],tuple(x['from'])) for p in pdf for x in p.get_links() if 'uri' in x]
        assert len(links)==8
        assert 'vectors182.py' in pages[9] and 'alternate182.py' in pages[16]
        assert 'fullmultiplicity' in dense(pages[8])
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100,200)])
                for p in pdf]
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument('--strict',action='store_true')
parser.add_argument('builds',type=Path,nargs='*')
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error('--strict requires a fresh PDF build')
main=base/'GST_v3.182_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='d69a68bcf4e26c52131fecc84421ea6ce6ed4f0ec50aae079abdb734a97ef9f3'
assert '975a2f0c9e939abc1cff10202d5dcec7ccd1aba14020c86d51c5e712488844a3' in readme
orig=inspect(main)
print('18 pages, 42 numbers, 357 parenthesis pairs, links, guide, references and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text, links or pixels differ: '+str(path)
    print('All 18 pages agree in links, text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='975a2f0c9e939abc1cff10202d5dcec7ccd1aba14020c86d51c5e712488844a3', 'All content checks passed. TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File '+str(path)
        print('Two-pass build hash matches.')
