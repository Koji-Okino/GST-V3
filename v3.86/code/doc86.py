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
assert [re.findall(r'\\tag\{(\d+)\}',e) for e in displays]==[[str(n)] for n in range(1,29)]
assert len(re.findall(r'^## \d+',ja,re.M))==9
print('English and Japanese numbered displays identical, including tags 1 through 28.')

def strip(x):
    x=x.strip().strip(chr(96))
    return re.sub(r'\\texttt\{(.*)\}',r'\1',x).replace('$','').replace(r'\(','').replace(r'\)','')
tables=[]
for table in re.findall(r'\\midrule\n(.*?)\\bottomrule',tex,re.S):
    tables.append([[strip(x) for x in line[:-2].split(' & ')] for line in table.splitlines()])
jtab=[]
for table in re.findall(r'^\| --- .*?\n((?:\| .*?\n)+)',ja,re.M):
    jtab.append([[strip(x) for x in line[1:-1].split('|')] for line in table.splitlines()])
assert tables==jtab and len(tables)==6
assert len(tables[0])==9 and [row[0] for row in tables[0]]==['7']*3+['8']*6
assert 'Reproduce all nine census rows' in read('REVIEW.md')
assert tables[0]==[s.split() for s in read('results/counts_detail.log').splitlines()
                   if re.match(r'^[78] \d{5} ',s)]
p=[s.split() for s in read('results/python86.log').splitlines()]
assert [(a[0],int(a[2])) for a in tables[3]]==[(s,int(x)) for n,s,x,y in p if n=='7' and int(x)]
assert [(a[0],int(a[4])) for a in tables[5]]==[(s,int(y)) for n,s,x,y in p if n=='8' and int(y)]
for i in (3,5):
    for row in tables[i]:
        d=sum(map(int,row[0][:5]))
        e=sum(map(int,row[0][5:]))
        if i==3:assert [int(row[1]),d+e]==[d-1,15]
        else:assert list(map(int,row[1:4]))==[d,e,d-1] and d+e==17
words=[s.split() for s in read('results/signed_words.txt').splitlines() if ' alternation ' in s]
assert tables[4]==[[' '.join(x[4:]),x[3]] for x in words]
for degree,nt,nw,no,count,op in [('7',15,5,0,224,0),('8',25,18,6,15056,2442)]:
    pairs=[(int(a),int(b)) for n,m,a,b in p if n==degree]
    assert [len(pairs),sum(a>0 for a,b in pairs),sum(b>0 for a,b in pairs),
            sum(a for a,b in pairs),sum(b for a,b in pairs)]==[nt,nw,no,count,op]
print('Six bilingual tables agree. Census, five septic profiles, eight words and six octic profiles match logs.')
doi=['10.5281/zenodo.'+n for n in ('25330052','25327483')]
orcid='0009-0003-9273-9813'
head,title,desc,keywords,refs=re.split(r'\n\n## \w+\n\n',fields.strip())
assert re.findall(r'^## (.*)$',fields,re.M)==['Title','Description','Keywords','References']
assert head.splitlines()==['Version: v3.86','Publication date: 2026-12-19','Resource type: Preprint',
                           'DOI: '+doi[0],'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: '+orcid]
assert 'v ≤ 2n for n ≤ 7' in desc and 'v = 17' in desc and 'six split multiplicity profiles' in desc
assert len(desc.split('\n\n'))==3 and len(keywords.split(', '))==7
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
    assert len(pdf)==10
    for p in pdf:
        assert all(s in p.get_text() for s in ['v3.86','PREPRINT','19 December 2026'])
    titles=re.findall(r'\\sect\{([^}]+)\}',tex)
    assert len(titles)==9 and pdf.get_toc()==[[1,name,n] for name,n in zip(titles,range(2,11))]
    fonts={entry[0] for p in pdf for entry in p.get_fonts()}
    assert fonts and all(pdf.extract_font(f)[-1] for f in fonts)
    print('PDF metadata, 3 link targets, 9 bookmarks and 10 running heads verified.')
    print('Embedded fonts:',len(fonts))
