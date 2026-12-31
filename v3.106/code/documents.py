"""Check both sources, registration text, references, PDF and tables."""
from rebuild import ROOT, PDF, digest
import csv
import json
import re
import fitz

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

doi='10.5281/zenodo.25450215'
deps=['10.5281/zenodo.'+n for n in ('25450189','25450170','25450150')]
book='https://doi.org/10.1007/978-1-4757-3849-0'
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.106','Publication date: 2026-12-21','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==7 and 'Moving roots' in keywords
assert len(ref.splitlines())==4
for i,(line,d) in enumerate(zip(ref.splitlines(),deps),1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line.endswith('DOI '+d)
    assert line in ja
    assert '['+str(i)+'] '+line[3:].replace('DOI '+d,r'\bref{'+d+'}') in tex
line=ref.splitlines()[3]
assert line.startswith('4. Hartshorne, R. (1977).') and line.endswith(book) and line in ja
assert '[4] '+line[3:].replace(book,r'\url{'+book+'}') in tex
assert all(x in desc for x in ('exactly ten','31 vectors','16 when one moves','106,470','30,420','136,890','remain open','If the normalized labelled real set is finite'))
assert 'DRAFT' not in tex and 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja
assert '2026\u5e7412\u670821\u65e5' in ja
for filename in ['paper.tex','PROOF_ja.md','ZENODO.md','README.md','REVIEW.md']:
    s=read(filename)
    assert not any(ord(c)<32 and c!='\n' for c in s)
    assert not any(c in s for c in ('\u2060','\ufffc','\u200b','\ufeff'))
    assert not any(x in s.casefold() for x in ('todo','fixme'))
    if filename!='PROOF_ja.md':
        assert not re.search(r'[\u3040-\u30ff\u4e00-\u9fff]',s)
assert PDF=='GST_v3.106_EN.pdf'
print('Metadata, four references, distribution filenames and text hygiene verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=[]
for n in range(1,64):
    tags.append(str(n))
    tags += [str(n)+z for z in {25:'abcde',40:'ab',52:'a',56:'a',57:'abcde'}.get(n,'')]
assert len(eq)==77 and [re.search(r'\\tag\{(\d+[a-e]?)\}',s).group(1) for s in eq]==tags
assert len(re.findall('^## [1-6]',ja,re.M))==6
assert [f.name for f in ROOT.rglob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==28 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,4,7,13,18,26]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in [doi]+deps]+[book]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 28 pages, 6 bookmarks, 6 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
abstract=tex.split(r'\subhead{Abstract}')[1].split(r'\panel{')[0].strip()
import unicodedata
assert abstract.replace(' ','') in unicodedata.normalize('NFKC',pages[0]).replace('- ','').replace(' ','')
seen=[]
for i,page in enumerate(pdf):
    assert 'DRAFT' not in pages[i] and 'PREPRINT' in pages[i] and '21 December 2026' in pages[i]
    assert 'v3.106' in pages[i] and pages[i].endswith('/ '+str(i+1))
    assert all(35 < x[0] < x[2] < page.rect.width-35 for x in page.get_text('words'))
    for block in page.get_text('dict')['blocks']:
        for ln in block.get('lines',()):
            t=''.join(s['text'] for s in ln['spans']).strip()
            if ln['bbox'][0]>500 and re.fullmatch(r'\(\d+[a-e]?\)',t):
                seen.append(t[1:-1])
assert seen==tags,seen
print('All 77 displays match across the two sources. All 77 PDF numbers and headers verified.')

words=read('data/survivors.txt').splitlines()
rows=list(csv.DictReader(read('data/orbits.tsv').splitlines(),delimiter='\t'))
assert len(set(words))==len(words)==48 and len(rows)==14
assert sorted(int(r['size']) for r in rows)==[2]*4+[4]*10
seen=[]
for r in rows:
    seq=list(map(int,r['rows'].split(',')))
    assert len(seq)==int(r['size']) and min(seq)==int(r['representative'])
    assert words[min(seq)-1]==r['profile']+' '+r['word']
    seen.extend(seq)
assert sorted(seen)==list(range(1,49))
print('Inherited 48 words and 14 classes form the recorded partition.')

assert all(x in desc for x in ['35 more','further 22','fourteen additional','projective quintic row'])
assert all(w in tex and w in ja for w in ['011222200','011020222','101020222','011022220','101220202','155,811','remaining47.tsv'])
assert all(n in tex and n in ja for n in [r'30\,420',r'106\,470',r'136\,890',r'91\,260',r'91\,261',r'304\,200','+489888','-489888'])
assert not any(n in tex+ja+meta for n in [r'30\,510',r'106\,785',r'137\,295',r'91\,530',r'91\,531',r'305\,100','30,510','106,785','137,295'])
assert 'V_4,V_5,V_6' in tex and r'\dim\ker\Psi=1' in tex
for p in ROOT.rglob('*'):
    if not p.is_file() or p.suffix not in ['.md','.tex','.py','.tsv','.json','.txt','.log']:continue
    data=p.read_text('utf-8')
    assert all(c not in data for c in ('\u2060','\ufffc','\u200b','\ufeff')),p
    if p.name!='PROOF_ja.md':
        assert not re.search(r'[\u3040-\u30ff\u4e00-\u9fff]',data),p
print('Final transfer totals, signed minors, bounds and file text checks passed.')
