"""Compare the English source, Japanese displays, catalogue, PDF and metadata."""
from rebuild import ROOT, PDF
import re
import json
import fitz


def read(name):
    return (ROOT/name).read_text(encoding='utf-8')


doi='10.5281/zenodo.25384356'
prev='10.5281/zenodo.25384331'
orcid='0009-0003-9273-9813'
tex,ja,meta=map(read,('paper.tex','PROOF_ja.md','ZENODO.md'))
head,title,desc,keywords,ref=map(str.strip,re.split(r'^## .+\n',meta,flags=re.M))
assert head.splitlines()==['Version: v3.95','Publication date: 2026-12-20','Resource type: Preprint',
                          'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
assert title in tex and title in ja and orcid in ja and doi in ja
assert keywords in tex and len(keywords.split(', '))==9 and "Vieta's formulas" in keywords
assert len(ref.splitlines())==1 and ref.startswith('1. Okino, K. (2026). ')
assert ref.endswith('DOI '+prev) and ref in ja
assert ref[3:].replace(' — ',' --- ').replace('DOI '+prev,r'\bref{'+prev+'}')==tex.split('[1] ')[-1].split('\\par}')[0].replace(r'\emph{','').replace('Forms}.','Forms.')
assert all(x in desc for x in ['1-3-4-2','36','12','170','114','31','open'])
assert 'PREPRINT' in tex and '確定版' in ja
assert 'DRAFT' not in tex and '初稿' not in ja
assert not any(x in tex+ja for x in ('LEFT','ORBITS','TODO'))
assert not any(ord(c)<32 and c!='\n' for c in tex+ja)
print('Title, identifiers, preprint status, registration template and one reference verified.')
eq=re.findall(r'\\\[(.*?)\\\]',tex,re.S)
assert eq==re.findall(r'\$\$(.*?)\$\$',ja,re.S)
tags=list(range(1,51))
assert len(eq)==50 and [int(re.search(r'\\tag\{(\d+)\}',s).group(1)) for s in eq]==tags
print('50 numbered displays match between the two sources.')
assert [f.name for f in ROOT.glob('*.pdf')]==[PDF]
pdf=fitz.open(ROOT/PDF)
m=pdf.metadata
assert len(pdf)==16 and m['title']==title and m['author']=='Koji Okino'
assert m['subject']=='DOI '+doi and m['keywords']==keywords
assert [v[1] for v in pdf.get_toc()]==re.findall(r'\\sect\{([^{}]+)\}',tex)
assert [v[2] for v in pdf.get_toc()]==[2,3,5,7,10,14,16]
urls=[v['uri'] for page in pdf for v in page.get_links() if 'uri' in v]
assert urls==['https://orcid.org/'+orcid]+['https://doi.org/'+d for d in (doi,prev)]
fonts={v[0] for page in pdf for v in page.get_fonts()}
assert fonts and all(pdf.extract_font(x)[-1] for x in fonts)
print('PDF: 16 pages, 7 bookmarks, 3 link targets and',len(fonts),'embedded fonts.')
pages=[' '.join(page.get_text().split()) for page in pdf]
abstract=tex.split(r'\subhead{Abstract}')[1].split(r'\subhead{The surviving graph}')[0].strip()
assert abstract.replace(' ','') in pages[0].replace('- ','').replace(' ','')
seen=[]
for i,page in enumerate(pdf):
    assert 'PREPRINT' in pages[i] and '20 December 2026' in pages[i]
    for block in page.get_text('dict')['blocks']:
        for line in block.get('lines',()):
            t=''.join(s['text'] for s in line['spans']).strip()
            if line['bbox'][0]>500 and re.fullmatch(r'\(\d+\)',t):
                seen.append(int(t[1:-1]))
assert seen==tags,seen
print('The abstract, page headers, dates and 50 equation numbers match the PDF.')
for row in read('results/flow.tsv').splitlines()[1:]:
    p,r,n,l,q,h,_,k=row.split()
    assert ' '.join([p,r,n]) in pages[1]
    assert ' '.join([n,l,q,h,k]) in pages[15]
for line in read('data/survivors.txt').splitlines()[:8]:
    w=line.split()[1]
    assert w in eq[4] and w in pages[2]
for row in read('results/certcheck.tsv').splitlines()[1:]:
    i,w,pole,v,u,c,x,s,m,b,a,y,z,h,_=row.split()
    items=[i,w,pole,str(int(v)+int(u)+int(c)),x,b,str(int(a)+int(y)+int(z)),h]
    assert ' '.join(items) in pages[8]
    items[1]=r'\mathtt{'+w+'}'
    assert '&'.join(items) in eq[27]

def determinant_tables():
    """Recover the displayed rows from the same data as the two verifiers."""
    import logs
    import logsecond

    records = {row[0]: row for row in map(json.loads, read('data/logs.jsonl').splitlines())}
    for number, tag, page in ((19,33,11), (44,36,12)):
        _, profile, word, _, vectors, _, terms = records[number]
        assert [profile,word] == read('data/survivors.txt').splitlines()[number-1].split()
        data, _, arcs = logsecond.reconstruct(profile, word, vectors)
        assert arcs == logs.system(profile, word, vectors)[1]
        n = len(word)
        deg = dict(zip(logs.LET, map(int,profile)))

        def split(b, letter):
            return sum(b[k] for k in logs.S[letter])

        def factors(b):
            return ''.join(c for c in logs.LET if deg[c] and split(b,c)==0)

        if number == 19:
            used = [t for t in terms if t[0]=='der']
            g, = {t[1] for t in used}
            assert g == 8 and [i for i,c in enumerate(word.upper()) if c=='O'] == [5,g]
            indices = sorted({j for t in used for j in t[2]})
            assert indices == [0,3,7,8]
            assert data[7].values[1:4] == [-1,0,-1]
            assert data[8].values[3:7] == [-1,0,0,1]
        else:
            indices = [5,7,10,11,14]
            # Verify the finite premises of the argument on page 12.
            assert word == 'AGNffNkbMii'
            assert all(2*x == y+z for x,y,z in zip(vectors[5],vectors[10],vectors[14]))
            assert [data[j].values[8] for j in (10,14,11)] == [1,-1,1]
            diff = [x-y for x,y in zip(vectors[11],vectors[10])]
            assert diff == [0,0,1,-1,0] and -split(diff,'K') == 1
            assert factors(diff) == 'ABFILM' and sum(deg[c] for c in factors(diff)) == 9
            assert all(deg[c]==2 and c not in word.upper() for c in 'HL')
            assert all(split(vectors[5],c) for c in 'HL') and split(vectors[10],'L')
            assert [arcs[j] for j in (11,18,20)] == [(5,0),(8,0),(8,0)]
            assert r'r_{11}<r_{18}<r_{20}' in eq[36]

        expected = []
        for j in indices:
            b = vectors[j]
            assert set(b[:4]) <= {-1,0,1}
            form = ''.join(('+' if v>0 else '-')+c for c,v in zip('xyzw',b) if v).lstrip('+')
            sub = str(j) if j<10 else '{%d}' % j
            cells = ['V_'+sub, form, factors(b)]
            roots = [k for k in data[j].poles if k >= n]
            if number == 19:
                vals = data[j].values
                assert not vals[g] and len(roots)<=1
                assert all((g-arcs[k][0])%n > (arcs[k][1]-arcs[k][0])%n for k in roots)
                # The next visible mark fixes the sign just after g, with
                # one flip per intervening mark and one per half-turn.
                right = next(i for i in range(g+1,g+n) if vals[i%n])
                sign = vals[right%n]*(-1)**(right-g-1+right//n)
                arc = '(%d,%d)' % arcs[roots[0]] if roots else '-'
                direction = '+' if sign>0 else '-'
                cells += [arc, direction]
                index = str(roots[0]) if roots else 'None'
                label = arc if roots else '—'
                symbol = direction.replace('-','−')
                assert f'| V{j} | {index} | {label} | {symbol} |' in read('REVIEW.md')
            else:
                cells += [r',\,'.join(r'r_{%d}\in(%d,%d)' % (k,*arcs[k]) for k in roots)]
            expected.append('&'.join(cells))
        body = eq[tag-1].split(r'\hline')[1].split(r'\end{array}')[0]
        assert [x.strip() for x in body.split(r'\\')] == expected, (tag,expected)
        printed = ''.join(pages[page-1].split()).replace('−','-')
        table = ''.join(expected).replace(r'\in','∈').replace(r'\,','')
        for char in '{}&_':
            table = table.replace(char,'')
        assert table+'(%d)' % tag in printed, (page,table)
        print('Display (%d): %d rows agree with both reconstructions and the PDF.' % (tag,len(indices)))
    print('Checked the finite premises for (37). The strict comparisons use the proof on page 12.')


determinant_tables()

for line in read('data/logs.jsonl').splitlines():
    i,p,w,targets,V,W,T=json.loads(line)
    for j,(ws,ts) in enumerate(zip(W,T) if i==44 else [(W,T)]):
        strict=sum(t[-2]==-1 if t[0]=='der' else t[4]+t[5]==1 for t in ts)
        name=str(i)+(r'\,(-)' if i==44 and not j else r'\,(+)' if i==44 else '')
        values=[len(V),{19:16,44:14,50:18}[i],len(ws),strict,len(ts)-strict]
        assert name+'&'+'&'.join(map(str,values)) in eq[38]
        assert ' '.join(map(str,values)) in pages[12]
openrows=[r.split() for r in read('results/orbits.tsv').splitlines()[1:] if r.endswith('open')]
assert len(openrows)==31 and sum(int(r[3]) for r in openrows)==114
for i,p,w,n,ids,_ in openrows:
    assert f'{i} '+w+f' {n}' in pages[15]
    assert i+r'&\mathtt{'+w+'}&'+n in eq[49]
print('Both input profiles, 8 direct exclusions, 9 quadratic rows, 4 determinant cases,')
print('the partition and all 31 surviving class representatives agree with the tables.')
