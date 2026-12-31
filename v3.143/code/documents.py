"""Match English and Japanese displays and compare tables to certificate logs."""
import limit
import re
from rebuild import ROOT,PDF
def read(name):
    return (ROOT/name).read_text(encoding='utf-8')

en=read('paper.tex')
ja=read('PROOF_ja.md')
meta=read('ZENODO.md')
doi='10.5281/zenodo.25603211'
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.143','Publication date: 2026-12-25','Resource type: Preprint',
    'DOI: '+doi,'Creator: Okino, Koji','Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert re.findall('^## (.+)$',meta,re.M)==['Title','Description','Keywords','References']
_,title,abstract,keywords,refs=re.split(r'\n\n## [^\n]+\n\n',meta)
assert title.startswith('Generative Structural Theory v3.143 — ')
for s in ('pdftitle={'+title+'}', 'pdfsubject={DOI '+doi+'}', 'pdfkeywords={'+keywords+'}',
          'pdfauthor={Koji Okino}', '0009-0003-9273-9813', '25 December 2026',
          'PREPRINT', r'\bref{'+doi+'}'):
    assert s in en
assert doi in ja and '2026年12月25日' in ja and '確定版' in ja
assert en.split(r'\subhead{Abstract}')[1].split(r'\panel{')[0].strip()==abstract
assert 'twelve logs' in en and '12本のログ' in ja and 'all twelve' in read('README.md')
assert 'F_5=0' in en and 'F_5=0' in ja
assert refs==re.sub(r'^\[(\d)\]',r'\1.',ja.split('### 参考文献\n\n')[1].replace('\n\n','\n'),flags=re.M)
for i,(r,(v,d)) in enumerate(zip(refs.splitlines(),
        [(121,25507522),(137,25568004),(139,25583365),(140,25583375),
         (141,25603172),(142,25603195)],strict=True),1):
    assert r.startswith(f'{i}. Okino, K. (2026). Generative Structural Theory v3.{v} — ')
    assert r.endswith(f'. SD Lab LLC. DOI 10.5281/zenodo.{d}')
    a,b=r.split('. ',1)[1].split(' DOI ')
    assert rf'[{i}]\enspace '+a.replace(' — ',' --- ')+r' \bref{'+b+'}' in en
    assert f'[{i},' in en or f'[{i}]' in en
print("Version, date, DOI, abstract, keywords and six references agree.")
blocks=re.findall(r"\\\[\n(.*?)\n\\\]",en,re.S)
assert len(blocks)==40 and blocks==re.findall(r"\$\$\n(.*?)\n\$\$",ja,re.S)
for i,s in enumerate(blocks,1):
    assert s.endswith(r'\tag{'+str(i)+'}')
assert en.count(r'\sect{')==6 and re.findall(r'\\key\{Theorem (\d)\.',en)==list('123')
assert en.count(r'\key{Lemma 1.')==1
command='python -B code/replay.py --full'
assert all(x.splitlines().count(command)==1 for x in [en,ja,read('README.md')])
print("Six sections, three theorems, one lemma and 40 paired displays verified.")

def array(k):
    lines=blocks[k-1].splitlines()[2:-1]
    return [r.split('\\\\')[0].strip().replace(r'\infty','inf').replace(r'\ ','') for r in lines]

def center(a,b):
    return '('+a+','+b+')'
low=[]
for line in read('results/layers143.log').splitlines()[:-1]:
    a,b,s,A,B,m,L,h,N,d=line.split()
    if L!='0':
        assert s=='0'
        low.append('&'.join([center(a,b),A,B,m,L,N]))
assert len(low)==13 and low==array(21)
orig=[]; other=[]; last=None
for line in read('results/contact143.log').splitlines()[3:-1]:
    a,b,s,A,B,m,n,counts=line.split()
    entry='-' if counts=='-' else ','.join(k+'@'+str(i) for i,k in enumerate(counts.split(','),1) if int(k))
    if a==b=='0':
        assert m==n
        orig.append('&'.join([s,A,B,m,entry]))
    else:
        assert s=='0'
        other.append('&'.join([center(a,b) if last!=(a,b) else '',A,B,m,n,entry]))
        last=(a,b)
assert len(orig)==12 and orig==array(25)
assert len(other)==26 and other==array(26)
excluded=re.findall('Excluded ([0-3]{15}) maximum visible order 28',read('results/star143.log'))
assert len(excluded)==4 and excluded==re.findall(r'\\mathtt\{([0-3]{15})\}',blocks[30])
print("13 support tests, 38 weight rows and four excluded profiles match the logs.")
