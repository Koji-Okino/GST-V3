"""Check both sources, registration text, references, PDF and tables."""
from rebuild import ROOT, PDF, digest
import csv
import hashlib
import json
import re
import fitz

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

doi='10.5281/zenodo.25450170'
deps=['10.5281/zenodo.'+n for n in ('25450150','25450124','25416740')]
book='https://doi.org/10.1007/978-1-4757-3849-0'
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.104','Publication date: 2026-12-21','Resource type: Preprint',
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
assert all(x in desc for x in ('at least ten','108,486','30,996','139,482','remain open','If the normalized labelled real set is finite'))
assert 'PREPRINT' in tex and '確定版' in ja
assert 'DRAFT' not in tex.upper() and '初稿' not in ja
assert all(x in tex and x in ja for x in (r'5E+4\cdot2E=13E',r'14/4=7/2',r'q=-f/2\in k',r'1/4-1/6=1/12'))
assert 'Local notation' in tex and '節ごとの記号の使い分け' in ja
assert '2026年12月21日' in ja
for filename in ['paper.tex','PROOF_ja.md','ZENODO.md','README.md','REVIEW.md']:
    s=read(filename)
    assert not any(ord(c)<32 and c!='\n' for c in s)
    assert not any(c in s for c in ('\u2060','\ufffc','\u200b','\ufeff'))
    assert not any(x in s.casefold() for x in ('todo','fixme'))
    if filename!='PROOF_ja.md':
        assert not re.search(r'[\u3040-\u30ff\u4e00-\u9fff]',s)
assert PDF=='GST_v3.104_EN.pdf'
print('Metadata, four references, release filenames and text hygiene verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
# Exact display and registration text from the input to record 119.
assert hashlib.sha256('\n'.join(eq).encode('utf-8')).hexdigest()=='ac1561590fcaeda41933eff44c1a5263c0f2fb26bdbdaf895151ae4e40339096'
assert digest(ROOT/'ZENODO.md')=='0e3a686442ee64fe66cf5df1d7c41c717905e4d331b5d2147192973d1ef2302e'
print('The 57 display sources and ZENODO.md match the input to record 119.')
tags=list(range(1,58))
assert len(eq)==57 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
assert len(re.findall('^## [1-8]',ja,re.M))==8
assert [f.name for f in ROOT.rglob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==28 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,4,7,14,17,19,22,28]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in [doi]+deps]+[book]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 28 pages, 8 bookmarks, 6 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
abstract=tex.split(r'\subhead{Abstract}')[1].split(r'\panel{')[0].strip()
assert abstract.replace(' ','') in pages[0].replace('- ','').replace(' ','')
seen=[]
for i,page in enumerate(pdf):
    assert 'PREPRINT' in pages[i] and 'DRAFT' not in pages[i] and '21 December 2026' in pages[i]
    assert 'v3.104' in pages[i] and pages[i].endswith('/ '+str(i+1))
    assert all(35 < x[0] < x[2] < page.rect.width-35 for x in page.get_text('words'))
    for block in page.get_text('dict')['blocks']:
        for ln in block.get('lines',()):
            t=''.join(s['text'] for s in ln['spans']).strip()
            if ln['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
print('All 57 displays match across the two sources. All 57 PDF numbers and headers verified.')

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
