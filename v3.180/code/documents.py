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
assert head=="""Version: v3.180
Publication date: 2026-12-29
Resource type: Preprint
DOI: 10.5281/zenodo.25721065
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25721042','25716383','25716377','25716318','25707401','25707388','25707361']
assert len(refs)==7
for i,(ref,v,id0) in enumerate(zip(refs,[179,178,177,176,175,174,173],records,strict=True),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0

assert 'generator excess three' in desc and '111224422422330' in desc
assert 'invariance of any one outer record' in desc
assert len(re.findall(r'^\\sect\{',tex,re.M))==4
assert re.findall(r'^## (\d+)',ja,re.M)==list('1234')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('1234')
assert re.findall(r'^\*\*\u5b9a\u7406(\d+)\*\*',ja,re.M)==list('1234')
assert re.findall(r'\\key\{Lemma (\d+)\.',tex)==list('12')
assert re.findall(r'^\*\*\u88dc\u984c(\d+)\*\*',ja,re.M)==list('12')
assert 'Corollary 1.' in tex and '**\u7cfb1**' in ja
assert len(ja.splitlines())==891 and '10.5281/zenodo.25721065' in ja
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==77 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,78)]
assert all(line.count('$')%2==0 for line in ja.splitlines())
assert 'Proposition 1.' in tex and '**\u547d\u984c1**' in ja
for t in (tex,ja,meta,readme):
    assert 'SD Lab LLC' in t
assert all(f'[{i},' in tex for i in range(1,8))
print('Zenodo fields, authorship, seven sources and 77 paired displays verified.')
ranges=[(3,18),(19,27),(28,33),(34,38)]
for file,n in {'gap180':455,'boundary180':55,'five180':5166,'seven180':40,'improvements180':5}.items():
    rows=table('results/'+file+'.tsv')
    assert len(rows)==n
    assert str(n) in readme
for r in table('results/improvements180.tsv'):
    assert r['profile'] in tex and r['profile'] in ja
    assert r['observed'] in tex and r['observed'] in ja
    assert r['bound179']=='7' and r['bound180']=='6'
assert Counter(int(r['bound180']) for r in table('results/five180.tsv'))=={1:1135,2:404,4:2814,5:172,6:601,7:37,8:3}
assert '111222422422332' in tex and '111224422422330' in ja
assert '305' in read('results/ranks180.log') and '120' in read('results/ranks180.log')
assert re.findall(r'projected (\d+)',read('results/eight180.log'))==['45','35','37','29']
assert read('results/eight180.log').count('dimension, rank, powers')==30
assert '1156' in read('results/wind180.log')
assert '02e77a598a82c6ad632d0b641aa94790b75399cb0eec3981cf8e6a70c24b10a6' in readme
assert 'Final distribution' in readme
assert 'Nonzero socle moments: 22' in read('results/direct180.log')
assert '1156/232/200' in read('results/reverse180.log')
assert '48 quartics, 24 with repeated factors' in read('results/norm180.log')
assert 'all 120 columns' in read('results/eight180.log')
assert 'coprime sextics' in read('results/quartic180.log')
assert '0<s<d<1' in tex and '0<s<d<1' in ja
assert '1<d<s' in tex and '1<d<s' in ja
assert '2v_1j_0-sq=0' in tex
assert all('research_draft' not in t for t in (tex,ja,meta,readme))
print('Five tables and the rank, order and elimination logs verified.')
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==39
        assert [e[2] for e in pdf.get_toc()]==[3,19,28,34]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25721065'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25721065']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.180' in v and 'PREPRINT' in v and '29 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert all('DRAFT' not in t for t in pages)

        assert 'Third Laurent Coefficients' in pages[0]
        assert all(f'{a}\u2013{b}' in dense(pages[0]) for a,b in ranges)
        for i,j in enumerate([3,19,28,34],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        assert 'Corollary1.' in dense(pages[16])
        assert '111222422422332' in pages[18] and '111224422422330' in pages[18]
        assert '5126' in pages[32] and 'eight180.py' in pages[36]
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==561
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,78)))
        assert [line.strip() for line in pages[-1].splitlines() if 'replay.py' in line]==['python -B code/replay.py --full']
        links=[(p.number,x['uri'],tuple(x['from'])) for p in pdf for x in p.get_links() if 'uri' in x]
        assert len(links)==9
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100,200)])
                for p in pdf]
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument('--strict',action='store_true')
parser.add_argument('builds',type=Path,nargs='*')
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error('--strict requires a fresh PDF build')
main=base/'GST_v3.180_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='4817bdb3e7b83fd8356a2fa3b5f851d17a37c05e4ee86d5d489c2a1e957e9629'
assert 'c228e702eda86dd31354a750493553c436ad62654b60c08a22d14dec309cd682' in readme
orig=inspect(main)
print('39 pages, 77 numbers, 561 parenthesis pairs, links, guide, references and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text, links or pixels differ: '+str(path)
    print('All 39 pages agree in links, text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='c228e702eda86dd31354a750493553c436ad62654b60c08a22d14dec309cd682', 'All content checks passed. TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File '+str(path)
        print('Two-pass build hash matches.')
