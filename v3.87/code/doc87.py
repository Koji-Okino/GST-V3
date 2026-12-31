"""Check the paper against the Japanese text, the computations and deposit fields."""
from rebuild import ROOT, PDF
import re
import fitz
if not __debug__:raise RuntimeError("Enable assertions")

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')
tex,ja,fields=[read(f) for f in ('paper.tex','PROOF_ja.md','ZENODO.md')]
expr=r'\\\[(.*?)\\\]'
displays=re.findall(expr,tex,re.S)
assert displays==re.findall(expr,ja,re.S)
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in displays]==[[str(n)] for n in range(1,40)]
assert len(re.findall(r'^## \d+',ja,re.M))==10
print('English and Japanese numbered displays identical, including tags 1 through 39.')

projective = r'\(4E_h(u+wx,1+x)=u^2x^2-2uw\bigl(2(w-u)^2-1\bigr)x+w^2.\)'
for version in (tex,ja):
    assert version.count(projective) == 1
    assert version.index(r'\tag{24}') < version.index(projective) < version.index(r'\tag{25}')
    assert r'k\ge0' in version.split(r'\tag{33}')[1].split(r'\tag{34}')[0]
print('Unnumbered projective identity in Section 7 and k >= 0 before (34) checked in both texts.')

def strip(x):
    x=x.strip().strip(chr(96))
    return re.sub(r'\\texttt\{(.*)\}',r'\1',x).replace('$','').replace(r'\(','').replace(r'\)','')
tables=[]
for table in re.findall(r'\\midrule\n(.*?)\\bottomrule',tex,re.S):
    tables.append([[strip(x) for x in line[:-2].split(' & ')] for line in table.splitlines()])
jtab=[]
for table in re.findall(r'^\| --- .*?\n((?:\| .*?\n)+)',ja,re.M):
    jtab.append([[strip(x) for x in line[1:-1].split('|')] for line in table.splitlines()])
for row in jtab[0]:
    row[5]=re.sub(r'\u7b2c(\d+)\u7bc0',r'Section \1',row[5])
assert tables==jtab and list(map(len,tables))==[6,3,3]
from profiles87 import PROFILES
assert [row[1] for row in tables[0]]==list(PROFILES)
for row in tables[0]:
    d,e=sum(map(int,row[1][:5])),sum(map(int,row[1][5:]))
    assert list(map(int,row[2:5]))==[d,e,16-e] and d+e==17
assert tables[1]==[[r'K_{ij}','3','0','2','-1'],[r'\varphi','0','0','1','1'],
                   [r'G_{ij}','9','0','0','-3']]
from itertools import combinations
for r in tables[2]:
    row=int(r[0])
    v=dict(zip(['1','2','3','4','5']+[''.join(x) for x in combinations('12345',2)],
               map(int,PROFILES[row-1])))
    def residual(a,b):
        return 8-sum(u for p,u in v.items() if (a in p)==(b in p))
    assert r[1]==('3' if row==4 else '1,2,3')
    for c in r[1].split(','):
        assert int(r[2])==v['123'.replace(c,'')]
    assert r[3:]==[f"({residual(a,'4')},{residual(a,'5')})" for a in '123']
summary=[line.split() for line in read('results/cpp87.log').splitlines()]
assert [s for s,n in summary]==list(PROFILES)
assert [int(n) for s,n in summary]==[8,346,680,52,276,1080]
assert sum(int(n) for s,n in summary)==2442
print('Three bilingual tables agree. All six profiles, residual degrees and six inherited counts agree.')
doi=['10.5281/zenodo.'+n for n in ('25361239','25330052')]
orcid='0009-0003-9273-9813'
head,title,desc,keywords,refs=re.split(r'\n\n## \w+\n\n',fields.strip())
assert re.findall(r'^## (.*)$',fields,re.M)==['Title','Description','Keywords','References']
assert head.splitlines()==['Version: v3.87','Publication date: 2026-12-19','Resource type: Preprint',
                           'DOI: '+doi[0],'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert 'v ≤ 2n for n ≤ 8' in desc and 'v = 19' in desc and 'v = 17' in desc and 'six split multiplicity profiles' in desc
assert len(desc.split('\n\n'))==3 and len(keywords.split(', '))==8
assert len(refs.splitlines())==1 and ja.rstrip().endswith(refs)
for text in [tex.split(r'\begin{document}')[-1],ja,fields]:
    assert re.findall(r'10\.5281/zenodo\.\d+',text)==doi
ref=refs.replace('1. Okino, K.','[1] Okino, K.').replace(' — ',' --- ').replace('DOI '+doi[1],r'\bref{'+doi[1]+'}')
assert ref in tex.replace(r'\emph{Generative','Generative').replace('Forms}. SD','Forms. SD')
print('Deposit fields in order. The reference and both identifiers agree.')
with fitz.open(ROOT/PDF) as pdf:
    meta=pdf.metadata
    assert [meta[k] for k in ['title','author','subject','keywords']]==[title,'Koji Okino','DOI '+doi[0],keywords]
    targets=[x.get('uri') for p in pdf for x in p.get_links()]
    assert targets==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in doi]
    assert len(pdf)==11
    for p in pdf:
        assert all(s in p.get_text() for s in ['v3.87','PREPRINT','19 December 2026'])
    displayed = [int(m) for p in pdf for m in re.findall(r'(?m)^\s*\((\d+)\)\s*$', p.get_text())]
    assert displayed == list(range(1,40)), displayed
    titles=re.findall(r'\\sect\{([^}]+)\}',tex)
    assert len(titles)==10 and pdf.get_toc()==[[1,name,n] for name,n in zip(titles,range(2,12))]
    fonts={entry[0] for p in pdf for entry in p.get_fonts()}
    assert fonts and all(pdf.extract_font(f)[-1] for f in fonts)
    print('PDF metadata, 3 link targets, 10 bookmarks and 11 running heads verified.')
    print('Embedded fonts:',len(fonts))
