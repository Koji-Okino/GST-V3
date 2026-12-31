"""Verify registration, manuscript agreement, PDF metadata, page text and table references."""
import limit
import re,unicodedata
import fitz
from rebuild import ROOT,PDF

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

doi='10.5281/zenodo.25453816'
deps=['10.5281/zenodo.'+n for n in ('25450230','25450215','25450189','25450170')]
book='https://doi.org/10.1007/978-1-4757-3849-0'
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.108','Publication date: 2026-12-21','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==7
assert len(ref.splitlines())==5
for i,(line,d) in enumerate(zip(ref.splitlines(),deps),1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line.endswith('DOI '+d)
    assert line in ja
    assert '['+str(i)+'] '+line[3:].replace('DOI '+d,r'\bref{'+d+'}') in tex
line=ref.splitlines()[4]
assert line.startswith('5. Hartshorne, R. (1977).') and line.endswith(book) and line in ja
assert '[5] '+line[3:].replace(book,r'\url{'+book+'}') in tex
assert all(x in desc for x in ('at least eleven','six ten-root','237 initial','138 remain','70 reflection',
    '105,273','30,078','135,351','remain open','If the normalized labelled real set is finite'))
assert 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja
assert '2026\u5e7412\u670821\u65e5' in ja
assert PDF=='GST_v3.108_EN.pdf'
print('Metadata, title, five references, keywords and preprint designation verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,55))
assert len(eq)==54 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
assert len(re.findall('^## [1-7]',ja,re.M))==7
assert [f.name for f in ROOT.rglob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==28 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,4,6,10,15,21,27]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in [doi]+deps]+[book]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 28 pages, 7 bookmarks, 7 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
def squash(t):
    return unicodedata.normalize('NFKC',t).replace('- ','').replace(' ','')
assert squash(desc.split('\n')[0]) in squash(pages[0])
seen=[]
for i,page in enumerate(pdf):
    assert 'PREPRINT' in pages[i] and '21 December 2026' in pages[i]
    assert 'v3.108' in pages[i] and pages[i].endswith('/ '+str(i+1))
    assert all(35<x[0]<x[2]<page.rect.width-35 for x in page.get_text('words'))
    for block in page.get_text('dict')['blocks']:
        for ln in block.get('lines',()):
            t=''.join(s['text'] for s in ln['spans']).strip()
            if ln['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
assert not any('DRAFT' in p or '\ufffd' in p for p in pages)
assert all(ord(c)>=32 for p in pages for c in p)
# Large parentheses in (53) must survive text extraction, on both sides.
line53=pages[26].split('B =',1)[1].split('(53)',1)[0].replace(' ','')
assert line53.startswith('(((24') and line53.count('(')==line53.count(')')==3
assert '54)\u00b73' in line53 and line53.endswith('30078.')
print('The three nested pairs of parentheses in (53) survive extraction.')
print('All 54 numbered displays agree in both manuscripts. PDF numbers and headers verified.')
actual=set(re.findall(r'\\mathtt\{(\d{9})\}',eq[9]))
expected={s.split('\t')[1] for s in read('results/remaining6.tsv').splitlines()[1:]}
assert len(actual)==6 and expected==actual and all(w in pages[3] for w in expected)
assert all(n in tex and n in ja for n in [r'30\,078',r'105\,273',r'135\,351',r'90\,234',r'90\,235',r'300\,780'])
def words(i):
    return re.findall(r'\\mathtt\{(\d{9})\}',eq[i-1])
def mirror(w):
    return ''.join(w[i] for i in (1,0,2,5,6,3,4,8,7))
for i,level in [(24,'cubic'),(26,'open')]:
    cases=words(i)
    expected={r[1] for r in (s.split('\t') for s in read('results/eleven.tsv').splitlines()[1:])
              if r[3]==level}
    assert 2*len(cases)==len(expected) and expected==set(cases+[mirror(w) for w in cases])
    assert all(w in pages[12 if i==24 else 13] for w in cases)
    assert len(cases)==len(set(cases))
fixed=[w for w in words(14) if mirror(w)==w]
assert len(fixed)==2 and set(words(14)+[mirror(w) for w in words(14)])==actual
for line in read('results/contact.tsv').splitlines()[1:]:
    e,w,s,y,z,c,d,t,n,a,b=line.split('\t')
    assert r'\mathtt{'+w+'}&'+'&'.join([e,s,n,a,b]) in eq[9]
    assert '&'.join([s,y,z,c,d,t]) in eq[7]
assert all(r'\tag{'+str(i)+'}' in eq[i-1] for i in tags)
for p in ROOT.rglob('*'):
    if not p.is_file() or p.suffix not in ['.md','.tex','.py','.tsv','.json','.txt','.log']:continue
    data=p.read_text('utf-8')
    assert all(c not in data for c in ('\u2060','\ufffc','\u200b','\ufeff')),p
    if p.name!='PROOF_ja.md':
        assert not re.search(r'[\u3040-\u30ff\u4e00-\u9fff]',data),p
    if p.suffix in ['.md','.tex']:
        assert not any(ord(c)<32 and c!='\n' for c in data)
        assert not any(x in data.casefold() for x in ('todo','fixme'))
print('Ten-root contacts, eleven-root cases, bounds and text checks verified.')
