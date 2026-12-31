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
assert head=="""Version: v3.179
Publication date: 2026-12-29
Resource type: Preprint
DOI: 10.5281/zenodo.25721042
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25716383','25716377','25716318','25707401','25707388','25707361']
assert len(refs)==6
for i,(ref,v,id0) in enumerate(zip(refs,[178,177,176,175,174,173],records,strict=True),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0

assert 'at most two' in desc and 'dimension at most one' in desc
assert '[5, Section 4, (42)]' in tex and '[5, \u7b2c4\u7bc0\u3001\u5f0f(42)]' in ja
assert len(re.findall(r'^\\sect\{',tex,re.M))==4
assert re.findall(r'^## (\d+)',ja,re.M)==list('1234')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('1234')
assert re.findall(r'^\*\*\u5b9a\u7406(\d+)\*\*',ja,re.M)==list('1234')
assert re.findall(r'\\key\{Lemma (\d+)\.',tex)==list('12')
assert re.findall(r'^\*\*\u88dc\u984c(\d+)\*\*',ja,re.M)==list('12')
assert 'Corollary 1.' in tex and '**\u7cfb1**' in ja
assert len(ja.splitlines())==694 and '10.5281/zenodo.25721042' in ja
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==53 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,54)]
assert all(line.count('$')%2==0 for line in ja.splitlines())
for t in (tex,ja,meta,readme):
    assert all(ord(c)>=32 or c=='\n' for c in t)
assert 'GST_v3.179_distribution.zip' in readme
ranges=[(3,14),(15,19),(20,24),(25,28)]
for i,(a,b) in enumerate(ranges,1):
    assert f'{i}. Pages {a}\u2013{b}.' in readme and f'&{a}--{b}' in tex
assert all(s in tex and s in ja for s in ['-17/9','5121','455','404',r'\mu(J_p)\le e_p+1','100001222122221','111223322423322','687'])
print('Four theorems, two lemmas, one corollary, 53 paired displays, 694 Japanese lines and six references.')
for n in ('local179','trace179','line179','gap179','witness179','seven179','fibers179','eight179','tables179','small179'):
    assert n+'.py' in readme and read('results/'+n+'.log').strip()
assert '17 404 403' in read('results/trace179.log')
assert '2047 degrees Z+, Z-, B 18 16 687' in read('results/line179.log')
assert 'gcds 1 1' in read('results/line179.log')
assert 'Both signs in (32)' in read('results/gap179.log')
assert all(r'c+3b=-\varepsilon_r\left(' in t for t in (ja,tex))
assert all(all(w in t for w in ['11/6','trace179.py','line179.py','2047','2053']) for t in (tex,ja,readme))
assert '57 polynomial' in read('results/witness179.log')
assert 'at 1009 regular points' in read('results/eight179.log')
for n,idx in [('data/gap178',456),('data/boundary178',56),('results/gap179',455)]:
    assert table(n+'.tsv')[idx-1]['profile']=='111223322423322'
assert '111223322423322' not in read('results/boundary179.tsv')
for row in table('results/improvements179.tsv'):
    line=[row[k] for k in ('id','profile','observed')]+[row['a']+','+row['b']]
    assert '| '+' | '.join(line)+' |' in ja
    assert all(v in tex for v in line)
    assert f"{row['id']} " in read('results/seven179.log')
assert Counter(int(r['bound179']) for r in table('results/five179.tsv'))=={1:1135,2:404,4:2814,5:172,6:596,7:42,8:3}
print('Input and output row numbers, five improvements, counts and proof logs checked.')
def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==29
        assert [e[2] for e in pdf.get_toc()]==[3,15,20,25]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25721042'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25721042']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.179' in v and 'PREPRINT' in v and '29 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert all('DRAFT' not in t for t in pages)

        assert 'Equality of Obstruction Ideals' in pages[0]
        assert all(f'{a}\u2013{b}' in dense(pages[0]) for a,b in ranges)
        for i,j in enumerate([3,15,20,25],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        assert 'Corollary1.' in dense(pages[13]) and '111223322423322' in pages[14]
        assert all(x in pages[6] for x in ('trace179.py','404'))
        assert all(x in pages[11] for x in ('11/6','17/9'))
        assert all(x in pages[27] for x in ('line179.py','2047','2053'))
        assert '5121' in pages[23] and '687' in pages[27]
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==444
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,54)))
        assert [line.strip() for line in pages[-1].splitlines() if 'replay.py' in line]==['python -B code/replay.py --full']
        links=[(p.number,x['uri'],tuple(x['from'])) for p in pdf for x in p.get_links() if 'uri' in x]
        assert len(links)==8
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100,200)])
                for p in pdf]
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument('--strict',action='store_true')
parser.add_argument('builds',type=Path,nargs='*')
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error('--strict requires a fresh PDF build')
main=base/'GST_v3.179_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='ed64d09c1fd6849018dbf6e328e3a45cd73f8a8c2fc9038172ddd7c5a35af343'
assert 'ab675b30698551b73a7c667f280b8a2dfc3120561f95ed1a0481722c91c14fb2' in readme
orig=inspect(main)
print('29 pages, 53 numbers, 444 parenthesis pairs, links, guide, references and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text, links or pixels differ: '+str(path)
    print('All 29 pages agree in links, text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='ab675b30698551b73a7c667f280b8a2dfc3120561f95ed1a0481722c91c14fb2', 'All content checks passed. TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File '+str(path)
        print('Two-pass build hash matches.')
