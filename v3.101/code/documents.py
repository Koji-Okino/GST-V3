"""Check metadata, displays, tables, PDF structure and internal digests."""
from rebuild import ROOT, PDF, digest
import csv
import json
import re
import fitz

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

doi='10.5281/zenodo.25431840'
deps=['10.5281/zenodo.'+n for n in ('25416740','25416757','25416775','25416790','25416809')]
book='https://doi.org/10.1007/978-1-4757-3849-0'
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.101','Publication date: 2026-12-21','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==8 and 'Ramification' in keywords
assert len(ref.splitlines())==6
for i,(line,d) in enumerate(zip(ref.splitlines(),deps),1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line.endswith('DOI '+d)
    assert line in ja
    assert '['+str(i)+'] '+line[3:].replace(' — ',' --- ').replace('DOI '+d,r'\bref{'+d+'}') in tex
line=ref.splitlines()[5]
assert line.startswith('6. Hartshorne, R. (1977).') and line.endswith(book) and line in ja
assert '[6] '+line[3:].replace(book,r'\url{'+book+'}') in tex
assert all(x in desc for x in ('rank at least 14','rank 15','76 orders','21 classes','remain open'))
assert 'PREPRINT' in tex and '\u78ba\u5b9a\u7248' in ja and '2026\u5e7412\u670821\u65e5' in ja
assert not any(ord(c)<32 and c!='\n' for c in tex+ja+meta)
for filename in ['paper.tex','PROOF_ja.md','ZENODO.md','README.md','REVIEW.md']:
    contents=read(filename)
    assert not any(c in contents for c in ('\u2060','\ufffc','\u200b','\ufeff'))
    assert not any(x in contents.casefold() for x in ('todo','fixme','draft','\u521d\u7a3f'))
    if filename!='PROOF_ja.md':
        assert not re.search(r'[\u3040-\u30ff\u4e00-\u9fff]',contents)
assert PDF == 'GST_v3.101_EN.pdf'
assert 'If the whole normalized real set is finite' in desc
print('Preprint metadata, six references, final filenames and text hygiene verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,45))
assert len(eq)==44 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
assert len(re.findall('^## [1-7]',ja,re.M))==7
assert [f.name for f in ROOT.glob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==19 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,4,6,9,12,15,17]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in [doi]+deps]+[book]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 19 pages, 7 bookmarks, 8 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
abstract=tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Main results}')[0].strip()
assert abstract.replace(' ','') in pages[0].replace('- ','').replace(' ','')
seen=[]
for i,page in enumerate(pdf):
    assert 'PREPRINT' in pages[i] and '21 December 2026' in pages[i]
    assert 'v3.101' in pages[i] and pages[i].endswith('/ '+str(i+1))
    assert all(35 < x[0] < x[2] < page.rect.width-35 for x in page.get_text('words'))
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',()):
            t=''.join(s['text'] for s in line['spans']).strip()
            if line['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
print('All 44 displays match across the two sources. All 44 PDF numbers and headers verified.')
def table(name):
    return list(csv.DictReader(read('results/'+name+'.tsv').splitlines(),delimiter='\t'))
charts,orbits,ends,records=map(table,['charts','orbits','endpoints','triangle'])
assert len(charts)==6 and sum(int(r['count']) for r in charts)==76
assert len(orbits)==21 and sum(int(r['size']) for r in orbits)==76
assert sorted(int(r['size']) for r in orbits)==[2]*4+[4]*17
assert sorted(int(n) for r in orbits for n in r['rows'].split(','))==list(range(1,77))
words=[w.split()[1] for w in read('data/survivors.txt').splitlines()]
removed={1:'AGkbHHllM',6:'AGkbMiiJJ',33:'AjjIImBKg',75:'AmLLhhBKg'}
assert all(words[i-1]==word and word in read('REVIEW.md') for i,word in removed.items())
assert [w for i,w in enumerate(words,1) if i not in removed]==[r['word'] for r in ends]
assert len(ends)==76 and all(len(row)==34 for row in ends)
assert len(records)==2
for letter,row in zip('YZ',records):
    fields='multiplier marks residuals unmarked quadruples derivatives comparisons strict weak'.split()
    assert letter+'&'+'&'.join(row[x] for x in fields) in eq[43].replace(r'\,','')
    assert format(int(row['configurations']),',') in tex
    assert row['word'] in tex and row['word'] in ja
for number,value in [(33,30233088),(33,7558272),(34,219189888),(37,22674816),(39,30233088)]:
    assert str(value) in eq[number-1].replace(r'\,','')
    assert str(value) in read('results/bounds.log')
    assert format(value,',') in desc
assert '1521, 22, (10, 9, 5, 4, 6)' in read('results/criterion.log')
assert '140 Delta minors' in read('results/deformation.log')
assert 'The coefficient -3 is excluded.' in read('results/deformation.log')
assert 's^22674816' in read('results/jets.log')
assert 'All eight mathematical logs match.' in read('results/replay.log')
print('Certificate counts and weights, catalogue size, degree data and numerical bounds verified.')
for fn in ('REVIEW.md','README.md'):
    note=read(fn)
    assert '21 December 2026' in note and doi in note and 'v3.101' in note
record=json.loads(read('results/pdf_check.json'))
assert digest(ROOT/PDF)==record['distributed']['sha256']
assert all(h in read('README.md') for h in [digest(ROOT/PDF),record['builds'][0]['sha256']])
checklist=read('REVIEW.md').split('## Fifteen checks\n')[1].split('## The excluded class')[0]
assert list(map(int,re.findall(r'^\| ([0-9]+) \|',checklist,re.M)))==list(range(1,16))
assert re.findall(r'^\| (\d+) \| '+chr(96)+r'([A-Za-z]+)'+chr(96)+r' \|$',read('REVIEW.md'),re.M)==[(str(i),w) for i,w in removed.items()]
print('PDF digests and 15 review items verified.')
