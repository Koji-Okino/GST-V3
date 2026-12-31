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
assert head=="""Version: v3.181
Publication date: 2026-12-30
Resource type: Preprint
DOI: 10.5281/zenodo.25721083
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25721065','25721042','25716383','25716377','25716318']
assert len(refs)==5
for i,(ref,v,id0) in enumerate(zip(refs,[180,179,178,177,176],records,strict=True),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0

assert 'Generator Excess Three' in title and '111224422422330' in desc
assert 'seven completions in 24 choices' in desc
assert len(re.findall(r'^\\sect\{',tex,re.M))==3
assert re.findall(r'^## (\d+)',ja,re.M)==list('123')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('123')
assert re.findall(r'^\*\*\u5b9a\u7406(\d+)\*\*',ja,re.M)==list('123')
assert re.findall(r'\\key\{Proposition (\d+)\.',tex)==list('12')
assert re.findall(r'^\*\*\u547d\u984c(\d+)\*\*',ja,re.M)==list('12')
assert r'\key{Lemma 1.' in tex and '**\u88dc\u984c1**' in ja
assert len(ja.splitlines())==595 and '10.5281/zenodo.25721083' in ja
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==60 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,61)]
assert all(line.count('$')%2==0 for line in ja.splitlines())
assert all('SD Lab LLC' in t for t in (tex,ja,meta,readme))
assert all(f'[{i},' in tex for i in range(1,6))
print('Zenodo fields, authorship, five sources and 60 paired displays verified.')
ranges=[(3,14),(15,19),(20,24)]
for file,n in {'gap180':455,'boundary180':55,'five180':5166,'seven180':40,'improvements180':5}.items():
    rows=table('results/'+file+'.tsv')
    assert len(rows)==n
    assert str(n) in readme
assert Counter(int(r['bound180']) for r in table('results/five180.tsv'))=={1:1135,2:404,4:2814,5:172,6:601,7:37,8:3}
assert '111224422422330' in tex and '111224422422330' in ja
assert 'traversals: 6' in read('results/order181.log')
assert '91/96' in read('results/paired181.log')
assert 'comparisons: 39' in read('results/noncoprime181.log')
assert '16 upper gaps' in read('results/direct181.log')
assert '168 -1010160' in read('results/trace181.log') and '192 -410550' in read('results/trace181.log')
assert 'Final distribution' in readme
assert '研究初稿' not in ja and 'RESEARCH DRAFT' not in tex
assert '28 formal local examples verified over the rationals.' in read('results/local181.log')
assert len(read('results/local181.log').splitlines()) == 29
assert 'Two discriminants' in read('results/order181.log')
outer_ids = read('results/paired181.log').splitlines()[0].removeprefix('independent IDs ')
assert len(outer_ids.split(',')) == 14 and outer_ids in tex and outer_ids in ja
assert 'GST_v3.181_distribution.zip' in readme and 'local181.py' in ja and 'local181.py' in tex
assert 'f5a843bcda314574afec42339405d612251e2e080d0ef52cfddf2a06e3a30835' in readme
print('Five tables, inherited counts and new computation logs verified.')
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==25
        assert [e[2] for e in pdf.get_toc()]==[3,15,20]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25721083'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25721083']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.181' in v and 'PREPRINT' in v and '30 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert 'Equality of Obstruction Ideals' in pages[0]
        assert all(f'{a}\u2013{b}' in dense(pages[0]) for a,b in ranges)
        for i,j in enumerate([2,15,20],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        assert '111224422422330' in pages[14]
        assert '5126' in pages[24] and 'trace181.py' in pages[5]
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==441
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,61)))
        assert 'python -B code/replay.py --full' in pages[-1].splitlines()
        assert 'python -B code/replay.py --full' in [v.strip() for v in ja.splitlines()]
        assert outer_ids in dense(pages[22])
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
main=base/'GST_v3.181_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='51bf7a0611ce93e43546094976c32d8d5520a14dd6f57cfdb8ce39009ba00bd3'
assert 'c4232ecda563fa8a5d593538f639ca6f45b56985dde70a3c4785f62f436d02e4' in readme
orig=inspect(main)
print('25 pages, 60 numbers, 441 parenthesis pairs, links, guide, references and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text, links or pixels differ: '+str(path)
    print('All 25 pages agree in links, text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='c4232ecda563fa8a5d593538f639ca6f45b56985dde70a3c4785f62f436d02e4', 'All content checks passed. TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File '+str(path)
        print('Two-pass build hash matches.')
