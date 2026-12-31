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
assert head=="""Version: v3.174
Publication date: 2026-12-29
Resource type: Preprint
DOI: 10.5281/zenodo.25707388
Creator: Okino, Koji
Affiliation: SD Lab LLC
ORCID: 0009-0003-9273-9813"""
assert title in tex and title in readme and keys in tex
assert tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Keywords}')[0].strip()==desc
refs=bib.splitlines()
records=['25707361','25707341']
assert len(refs)==2
for i,(ref,v,id0) in enumerate(zip(refs,[173,172],records),1):
    assert ref.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} ')
    assert ref in ja
    name,doi=ref[3:].split(' DOI ')
    assert name+r' \bref{'+doi+'}' in tex and doi=='10.5281/zenodo.'+id0
assert len(ja.splitlines())==564
assert len(re.findall(r'^\\sect\{',tex,re.M))==4
assert re.findall(r'^## (\d+)',ja,re.M)==list('1234')
assert re.findall(r'\\key\{Theorem (\d+)\.',tex)==list('1234')
assert re.findall(r'^\*\*\u5b9a\u7406(\d+)\*\*',ja,re.M)==list('1234')
eq=re.findall(r'\\\[\n(.*?)\n\\\]',tex,re.S)
assert len(eq)==44 and eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in eq]==[[str(i)] for i in range(1,45)]
for index, term in [
    (5, r'\frac{\sum_{i=1}^{5}Z_i^2}{u}'),
    (10, r'-\operatorname{ord}(S+6I)\le 2j+1'),
    (12, r'(12-2a)p^2+(24+5a)p+120-2a'),
    (19, r'(35a+1140)X+(660-74a)Y+(480a-720)h'),
    (20, r'\frac{24h+96-21T}{16h+4T-14}'),
    (22, r'D+2X+Y+3V+3T+2L_{=}+3L_{\ne}'),
    (25, r'T_s\mid 4R_s^2-HP_s^2'),
    (33, r'\deg p_j\le 2+5e_A-N'),
    (36, r'D_i\mid C\big((r_i-r_x)p+c(l_i-l_x)q\big)'),
    (42, r'W_p=V_p^{e/\delta_p}'),
    (43, r'\dim_K J/(I+\mathfrak mJ)\le\mu(J)-c')
]:
    assert term in eq[index-1],index
assert all(line.count('$')%2==0 for line in ja.splitlines())
for t in (tex,ja,meta,readme):
    assert all(ord(c)>=32 or c=='\n' for c in t)
assert all(t in ja and t in tex for t in ['012224333112011','200002121122212','33/10','156/35','15/7','165','73','L(6,17)=4389'])
assert 'PREPRINT' in tex and r'\key{Lemma.}' in tex
assert 'Preprint • Koji Okino' in readme and 'L(6,17) = 4389' in readme
assert r'\ord(a-6)\ge3j-(2j+1)=j-1' in tex
assert r'\operatorname{ord}(a-6)\ge 3j-(2j+1)=j-1' in ja
assert 'including the original one' in tex and '\u5143\u3068\u540c\u3058\u5206\u5272' in ja
assert '4389' in read('results/local174.log')
assert len(table('results/small174.tsv'))==32 and len(table('results/eight174.tsv'))==120
assert ja.startswith('# GST v3.174\u3000\u5dee6') and '0009-0003-9273-9813' in ja and '10.5281/zenodo.25707388' in ja
assert 'GST_v3.174_distribution.zip' in readme
assert 'GST_v3.174_EN.pdf' in readme
print("Four sections, four theorems, 44 paired displays, 564 Japanese lines and two references.")
hashes={
'five173.tsv':'ee7bc563db146c54e811a5f971248096dd5555f78ab3c1efe41987c18e7d3810',
'low173.tsv':'306ac9c67504b7376bcd0b98c4326ad1ba5fa58ca7ac2f7317d95f00b14e9503',
'minimum163.txt':'ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e'}
assert {p.name:digest(p) for p in (base/'data').iterdir()}==hashes
old=table('data/five173.tsv')
rows=table('results/five174.tsv')
assert len(old)==len(rows)==5166
assert len({r['profile'] for r in rows})==196
assert len({(r['profile'],r['observed']) for r in rows})==len(rows)
small={r.split()[0] for r in read('data/minimum163.txt').splitlines()}
assert len(small)==14
counts=Counter()
mincounts=Counter()
moves=Counter()
for u,v in zip(old,rows):
    assert all(u[x]==v[x] for x in ('profile','observed','bound173'))
    a,b=int(v['bound173']),int(v['bound174'])
    assert b<=a
    counts[b]+=1
    if a!=b:
        moves[a,b]+=1
    else:
        assert v['method']=='-'
    if u['profile'] in small:
        assert a==b
        mincounts[b]+=1
assert mincounts=={1:183,2:39,4:562}
assert moves=={(7,4):3,(7,6):1,(9,8):14}
assert sorted(counts)==[1,2,4,5,6,7,8]
assert '&'.join(str(counts[k]) for k in sorted(counts)) in eq[28]
low=table('results/profiles174.tsv')
assert len(low)==len({(r['g'],r['n'],r['profile']) for r in low})==975
for g,n in sorted({(r['g'],r['n']) for r in low}):
    group=[r for r in low if r['g']==g and n==r['n']]
    num=[len(group)]
    for test in ('degree','outside','odd'):
        group=[r for r in group if r['stage']!=test]
        num.append(len(group))
    assert '&'.join([g,n,*map(str,num)]) in eq[25]
collision=table('results/collisions174.tsv')
assert len(collision)==615
for n in ('12','15'):
    f=Counter(r['status'] for r in collision if r['n']==n)
    assert '&'.join([n,*map(str,[f['outside'],f['pass'],f['fail'],f['outside']+f['pass']])]) in eq[27]
assert '165' in read('results/local174.log') and '73' in read('results/local174.log')
print('Three inherited inputs, 975 profiles, 615 collision tests, 5166 choices and 784 minimum cases verified.')

def inspect(file):
    with fitz.open(file) as pdf:
        assert len(pdf)==26
        assert [e[2] for e in pdf.get_toc()]==[2,10,14,20]
        assert pdf.metadata['title']==title and pdf.metadata['keywords']==keys
        assert pdf.metadata['author']=='Koji Okino'
        assert pdf.metadata['subject']=='DOI 10.5281/zenodo.25707388'
        assert {link['uri'] for p in pdf for link in p.get_links() if 'uri' in link}=={
            *('https://doi.org/10.5281/zenodo.'+d for d in records+['25707388']),
            'https://orcid.org/0009-0003-9273-9813'}
        pages=[p.get_text() for p in pdf]
        raw='\n'.join(pages)
        assert all('v3.174' in v and 'PREPRINT' in v and '29 December 2026' in v
                   and v.split()[-2:]==['/',str(i)] for i,v in enumerate(pages,1))
        assert dense(desc) in dense(pages[0])
        assert 'witnesses174.tsv' in pages[17] and '012224333112011' in pages[-1]
        assert 'L(6,17)=4389' in dense(pages[24]) and '165' in pages[24] and '73' in pages[24]
        assert 'includingtheoriginalone' in dense(pages[17])
        assert 'collisions174.tsv' in pages[12] and 'local174.py' in pages[24]
        assert all(dense(r[3:]) in dense(pages[-1]) for r in refs)
        assert raw.count('(')==raw.count(')')==294
        assert all(v.count('(')==v.count(')') for v in pages)
        assert '\ufffd' not in raw and all(ord(c)>=32 or c=='\n' for c in raw)
        assert not re.search(r'(?m)[A-Za-z]-[ \t]*$',raw)
        assert all(78<b[0] and b[2]<519 for p in pdf for b in p.get_text('blocks'))
        assert re.findall(r'^\((\d+)\)$',raw,re.M)==list(map(str,range(1,45)))
        assert [line.strip() for line in pages[-1].splitlines() if 'replay.py' in line]==['python -B code/replay.py --full']
        for i,j in enumerate([2,10,14,20],1):
            assert 'Theorem'+str(i)+'.' in dense(pages[j-1])
        links=[(p.number,x['uri'],tuple(x['from'])) for p in pdf for x in p.get_links() if 'uri' in x]
        assert len(links)==4
        return links,[(p.get_text(),*[sha256(p.get_pixmap(dpi=d).samples).digest() for d in (100,200)])
                for p in pdf]
parser=argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument('--strict',action='store_true')
parser.add_argument('builds',type=Path,nargs='*')
opt=parser.parse_args()
if opt.strict and not opt.builds:
    parser.error('--strict requires a fresh PDF build')
main=base/'GST_v3.174_EN.pdf'
assert list(base.rglob('*.pdf'))==[main] and digest(main) in readme
assert digest(main)=='f3f2b6f47c0318d664a882c9ef264ce566de319755eb4750e9073ba8d9cff4de'
assert 'dcae1d6d6a738f452a60b7f1fa0d1ea9b0b675f3253fbf6bed4a1df4294cb380' in readme
orig=inspect(main)
print('26 pages, 44 equation numbers, 294 parenthesis pairs, links and replay command verified.')
for path in opt.builds:
    assert inspect(path)==orig, 'Text, links or pixels differ: '+str(path)
    print('All 26 pages agree in links, text and RGB at 100 and 200 dpi.')
    if opt.strict:
        assert digest(path)=='dcae1d6d6a738f452a60b7f1fa0d1ea9b0b675f3253fbf6bed4a1df4294cb380', 'TeX hash differs. Check pdfTeX 1.40.26, packages and fonts. For a content comparison, omit --strict. File '+str(path)
        print('Two-pass build hash matches.')
