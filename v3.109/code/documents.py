"""Verify registration, manuscript agreement, PDF metadata, page text and table references."""
import limit
import re,unicodedata
import fitz
from rebuild import ROOT,PDF

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

doi='10.5281/zenodo.25453845'
deps=['10.5281/zenodo.'+n for n in ('25453816','25450230','25450215','25450189','25450170')]
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.109','Publication date: 2026-12-22','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==7
assert len(ref.splitlines())==5
for i,(line,d) in enumerate(zip(ref.splitlines(),deps),1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line.endswith('DOI '+d)
    assert line in ja
    assert '['+str(i)+'] '+line[3:].replace('DOI '+d,r'\bref{'+d+'}') in tex
assert all(x in desc for x in ('at least twelve','138 movement vectors','69 of the 70','140 initial','59 in 32','105,147','30,042','135,189','remain open','If the normalized labelled real set is finite'))
assert 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja
assert '2026\u5e7412\u670822\u65e5' in ja
assert PDF=='GST_v3.109_EN.pdf'
print('Metadata, title, five references, keywords and preprint designation verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,27))
assert len(eq)==26 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
assert len(re.findall('^## [1-7]',ja,re.M))==7
assert [f.name for f in ROOT.rglob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==16 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,4,7,9,11,13,15]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in [doi]+deps]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 16 pages, 7 bookmarks, 7 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
def squash(t):
    return unicodedata.normalize('NFKC',t).replace('- ','').replace(' ','')
assert squash(desc.split('\n')[0]) in squash(pages[0])
seen=[]
for i,page in enumerate(pdf):
    assert 'PREPRINT' in pages[i] and '22 December 2026' in pages[i]
    assert 'v3.109' in pages[i] and pages[i].endswith('/ '+str(i+1))
    assert all(35<x[0]<x[2]<page.rect.width-35 for x in page.get_text('words'))
    for block in page.get_text('dict')['blocks']:
        for ln in block.get('lines',()):
            t=''.join(s['text'] for s in ln['spans']).strip()
            if ln['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
assert not any('\ufffd' in p for p in pages)
assert all(ord(c)>=32 for p in pages for c in p)

assert all(q in tex and q in ja for q in (r'30\,042',r'105\,147',r'135\,189',r'90\,126',r'300\,420',r'90\,127'))
assert all(x not in (tex+ja+meta) for x in ('\u2060','\ufffc'))
assert all(t in pages[11] for t in ['000222222','110212122','110222211','112202022','112222200'])
assert all(t in tex and t in ja for t in ('111222200','000212222','111020222','010222212','001212222'))
print('All 26 numbered displays coincide. PDF equation numbers, fixed words and page headers verified.')

assert r'W=no(n-o)(n+o)(r-h)(p-j)' in tex and r'W=no(n-o)(n+o)(r-h)(p-j)' in ja
for s in (r'n^2(n-o)^3(n+o)',r'(0,-1,1,1)',r'K[[p]]/(p^2)',r'7-\varepsilon-j',r'12-\varepsilon-j-2r',r'\max(5-k,1)',r'\max(4-k,0)'):
    assert s in tex and s in ja,s
assert 'RESEARCH DRAFT' not in tex and all('RESEARCH DRAFT' not in p for p in pages)
print('Checked the row for (19), subset counts, separator, completed quotient and incidence bounds in both texts.')
