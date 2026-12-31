"""Verify registration, manuscript agreement, PDF metadata, page text and table references."""
import limit
import re,unicodedata
import fitz
from rebuild import ROOT,PDF

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

doi='10.5281/zenodo.25450230'
deps=['10.5281/zenodo.'+n for n in ('25450215','25450170')]
book='https://doi.org/10.1007/978-1-4757-3849-0'
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.107','Publication date: 2026-12-21','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==7
assert len(ref.splitlines())==3
for i,(line,d) in enumerate(zip(ref.splitlines(),deps),1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line.endswith('DOI '+d)
    assert line in ja
    assert '['+str(i)+'] '+line[3:].replace('DOI '+d,r'\bref{'+d+'}') in tex
line=ref.splitlines()[2]
assert line.startswith('3. Hartshorne, R. (1977).') and line.endswith(book) and line in ja
assert '[3] '+line[3:].replace(book,r'\url{'+book+'}') in tex
assert all(x in desc for x in ('exactly ten','six movement vectors','17 of the 47','further 24',
    '105,966','30,276','136,242','remain open','If the normalized labelled real set is finite'))
assert 'PREPRINT' in tex and 'DRAFT' not in tex
assert ja.startswith('# GST v3.107 \u78ba\u5b9a\u7248') and '\u521d\u7a3f' not in ja
assert '2026\u5e7412\u670821\u65e5' in ja
assert PDF=='GST_v3.107_EN.pdf'
print('Metadata, title, three references, keywords and preprint designation verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,44))
assert len(eq)==43 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
assert len(re.findall('^## [1-6]',ja,re.M))==6
assert [f.name for f in ROOT.rglob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==19 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,4,8,10,14,18]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in [doi]+deps]+[book]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 19 pages, 6 bookmarks, 5 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
def squash(t):
    return unicodedata.normalize('NFKC',t).replace('- ','').replace(' ','')
assert squash(desc.split('\n')[0]) in squash(pages[0])
seen=[]
for i,page in enumerate(pdf):
    assert 'PREPRINT' in pages[i] and '21 December 2026' in pages[i]
    assert 'v3.107' in pages[i] and pages[i].endswith('/ '+str(i+1))
    assert all(35<x[0]<x[2]<page.rect.width-35 for x in page.get_text('words'))
    for block in page.get_text('dict')['blocks']:
        for ln in block.get('lines',()):
            t=''.join(s['text'] for s in ln['spans']).strip()
            if ln['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
print('All 43 numbered displays agree in both manuscripts. PDF numbers and headers verified.')
actual=set(re.findall(r'\\mathtt\{(\d{9})\}',eq[4]))
expected={s.split('\t')[1] for s in read('results/remaining6.tsv').splitlines()[1:]}
assert len(actual)==6 and expected==actual and all(w in pages[2] for w in expected)
assert all(n in tex and n in ja for n in [r'30\,276',r'105\,966',r'136\,242',r'90\,828',r'90\,829',r'302\,760','2Y_0g_2'])
assert '2Y_0Ug_2' not in tex+ja
for phrase in ('u_{KA}=0','u_{GF}=0','(2x-y^2)^2','-6y^2/23','4-3=1','remaining47.tsv'):
    assert phrase in tex and phrase in ja,phrase
for p in ROOT.rglob('*'):
    if not p.is_file() or p.suffix not in ['.md','.tex','.py','.tsv','.json','.txt','.log']:continue
    data=p.read_text('utf-8')
    assert all(c not in data for c in ('\u2060','\ufffc','\u200b','\ufeff')),p
    if p.name!='PROOF_ja.md':
        assert not re.search(r'[\u3040-\u30ff\u4e00-\u9fff]',data),p
    if p.suffix in ['.md','.tex']:
        assert not any(ord(c)<32 and c!='\n' for c in data)
        assert not any(x in data.casefold() for x in ('todo','fixme'))
print('Six movement vectors, bounds, parameter normalization and text checks verified.')
