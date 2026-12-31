"""Check both sources, registration text, references, PDF and tables."""
from rebuild import ROOT, PDF, digest
import csv
import json
import re
import fitz

def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

doi='10.5281/zenodo.25450124'
deps=['10.5281/zenodo.'+n for n in ('25416775','25416809','25431840')]
book='https://doi.org/10.1007/978-1-4757-3849-0'
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.102','Publication date: 2026-12-21','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==8 and 'Obstruction theory' in keywords
assert len(ref.splitlines())==4
for i,(line,d) in enumerate(zip(ref.splitlines(),deps),1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line.endswith('DOI '+d)
    assert line in ja
    assert '['+str(i)+'] '+line[3:].replace(' — ',' --- ').replace('DOI '+d,r'\bref{'+d+'}') in tex
line=ref.splitlines()[3]
assert line.startswith('4. Hartshorne, R. (1977).') and line.endswith(book) and line in ja
assert '[4] '+line[3:].replace(book,r'\url{'+book+'}') in tex
assert all(x in desc for x in ('rank 15','48 orders','14 classes','remain open','If the normalized real set is finite'))
assert 'RESEARCH DRAFT' not in tex and '研究初稿' not in ja
assert 'PREPRINT' in tex and '確定版' in ja and '2026年12月21日' in ja
for filename in ['paper.tex','PROOF_ja.md','ZENODO.md','README.md','REVIEW.md','TREE_GUIDE.md']:
    s=read(filename)
    assert not any(ord(c)<32 and c!='\n' for c in s)
    assert not any(c in s for c in ('\u2060','\ufffc','\u200b','\ufeff'))
    assert not any(x in s.casefold() for x in ('todo','fixme'))
    if filename!='PROOF_ja.md':
        assert not re.search(r'[\u3040-\u30ff\u4e00-\u9fff]',s)
assert PDF=='GST_v3.102_EN.pdf'
print('Metadata, four references, release filenames and text hygiene verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,60))
assert len(eq)==59 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
assert len(re.findall('^## [1-7]',ja,re.M))==7
assert [f.name for f in ROOT.rglob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==24 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,4,6,8,13,15,20]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in [doi]+deps]+[book]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 24 pages, 7 bookmarks, 6 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
abstract=tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{Main results}')[0].strip()
assert abstract.replace(' ','') in pages[0].replace('- ','').replace(' ','')
seen=[]
for i,page in enumerate(pdf):
    assert 'PREPRINT' in pages[i] and '21 December 2026' in pages[i]
    assert 'v3.102' in pages[i] and pages[i].endswith('/ '+str(i+1))
    assert all(35 < x[0] < x[2] < page.rect.width-35 for x in page.get_text('words'))
    for block in page.get_text('dict')['blocks']:
        for ln in block.get('lines',()):
            t=''.join(s['text'] for s in ln['spans']).strip()
            if ln['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
print('All 59 displays match across the two sources. All 59 PDF numbers and headers verified.')

def table(name):
    return list(csv.DictReader(read('results/'+name+'.tsv').splitlines(),delimiter='\t'))
charts,orbits,ends,trees,circuits=map(table,['charts','orbits','endpoints','trees','circuits'])
assert [int(r['count']) for r in charts]==[34,4,4,2,2,2]
assert len(orbits)==14 and sorted(int(r['size']) for r in orbits)==[2]*4+[4]*10
assert sorted(int(n) for r in orbits for n in r['rows'].split(','))==list(range(1,49))
words=[w.split()[1] for w in read('data/survivors.txt').splitlines()]
removed={int(i) for row in trees for i in row['members'].split(',')}
assert len(removed)==28 and len(trees)==7
assert [w for i,w in enumerate(words,1) if i not in removed]==[r['word'] for r in ends]
assert len(ends)==48 and all(len(row)==34 for row in ends)
assert len(circuits)==21 and sum(r['excluded_by']!='-' for r in circuits)==6
assert len([k for k in circuits if k['doubles'] in ('FH','FJ','FN','FO')])==4
review=read('REVIEW.md')
for row in trees:
    assert r'\mathtt{'+row['word']+'}&'+row['members']+'&'+row['depth']+'&'+row['leaves'] in eq[51]
    assert '| '+' | '.join(row[s] for s in ['row','word','members','leaves'])+' |' in review
assert [sum(int(x[key]) for x in trees) for key in ['four-point','derivative','triangle','leaves','terms','quadruples','placements']]==[462,19,95,583,150074,7514,229641]
for number,value,log in [(40,3732480,'reduced'),(40,11197440,'reduced'),(43,2799360,'reduced'),(48,6765120,'extra_count'),(50,3732480,'reduced'),(51,9331200,'jet_check')]:
    assert str(value) in eq[number-1].replace(r'\,','') and str(value) in read('results/'+log+'.log')
for value in [4665600,933120,2799360,6765120]:
    assert str(value) in tex.replace(r'\,','') and format(value,',') in desc
for n in ['14402480017721725','413639548442218787281476572143152']:
    assert n in eq[58] and n in read('results/samples.log')
assert 'Fourteen mathematical logs and nine tables verified.' in read('results/replay.log')
print('Orbit, certificate, degree, sample and table counts verified.')
for note in (review,read('README.md')):
    assert '21 December 2026' in note and doi in note and 'v3.102' in note
record=json.loads(read('results/pdf_check.json'))
assert digest(ROOT/PDF)==record['distributed']['sha256']
assert all(h in read('README.md') for h in [digest(ROOT/PDF),record['builds'][0]['sha256']])
checklist=review.split('## Eighteen checks\n')[1].split('## Seven input classes')[0]
assert list(map(int,re.findall(r'^\| ([0-9]+) \|',checklist,re.M)))==list(range(1,19))
print('PDF digests and 18 review items verified.')
placements,branches=map(table,['placements','branch_ranges'])
assert len(branches)==576 and len(placements)==7
for p,tr in zip(placements,trees):
    assert all(p[k]==tr[k] for k in ('row','word','leaves','placements','quadruples'))
    assert int(p['before_filters'])-int(p['filtered_out'])==int(p['placements'])
    assert int(p['compressed'])*2==int(p['side_checks'])
    group=[b for b in branches if b['row']==tr['row']]
    assert len(group)+1==int(tr['leaves'])
    assert group[0]['path']=='.' and int(group[0]['left_first'])==1
    assert int(group[0]['right_last'])==int(tr['leaves'])
    assert all(int(b['left_last'])+1==int(b['right_first']) for b in group)
assert [int(p['side_checks']) for p in placements]==[5354,2766,6970,8316,8922,10570,9254]
for k in (253606,23965,229641,26076,52152):
    assert all(format(k,',') in doc for doc in (tex,ja,read('TREE_GUIDE.md')))
assert '51 33 52' in read('results/local_check.log')
assert '327 739 1343' in read('results/jet_direct.log')
assert 'total\t39366\t224\t15\t15\t0\t0\t0' in read('results/sign_recount.log')
print('Branch and placement tables, synthetic ranks, jet totals and signs verified.')
