"""Compare both texts, the Zenodo record and the tables of candidates."""
import limit
from pathlib import Path
import sys, hashlib, json, re, zipfile
import gaps128 as g
import pq128 as pq
import isotropic128 as ga

root=Path(__file__).resolve().parents[1]
def read(n):
    return (root/n).read_text(encoding='utf-8')
en,ja,meta=map(read,['paper.tex','PROOF_ja.md','ZENODO.md'])
d=re.findall(r'\\\[\n(.*?)\n\\\]',en,re.S)
assert d==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S) and len(d)==42
# Pin the 42 checked displays even if the same change occurs in both texts.
assert hashlib.sha256('\n\n'.join(d).encode('utf-8')).hexdigest()=='ae96057ba14a7d2ed92dfda5d6c4db9794b09f77ec51b2d62ebf26b52130c369'
assert all(line.endswith(r'\tag{'+str(i)+'}') for i,line in enumerate(d,1))
assert en.count(r'\sect{')==6 and re.findall(r'^## (\d+)\u3000',ja,re.M)==list('123456')
assert re.findall(r'\\key\{Theorem (\d+)\.\}',en)==list('1234')
assert re.findall(r'\*\*\u5b9a\u7406(\d+)\*\*',ja)==list('1234')
assert 'PREPRINT' in en and 'DRAFT' not in en and '\u78ba\u5b9a\u7248' in ja and '\u521d\u7a3f' not in ja
assert r'\key{Theorem 2.} If $p=q$' in en and r'\key{Theorem 3.} At length three we have $(1+u^2)(1+v^2)\ne0$' in en
assert r'$xq\ne-yp$' in en and r'$xq\ne-yp$' in ja and r'$(xq)^2\ne(yp)^2$' in en and r'$(xq)^2\ne(yp)^2$' in ja
assert '2026\u5e7412\u670824\u65e5' in ja and '10.5281/zenodo.25560031' in ja
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.128','Publication date: 2026-12-24','Resource type: Preprint',
    'DOI: 10.5281/zenodo.25560031','Creator: Okino, Koji',
    'Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert re.findall(r'^## (.*)$',meta,re.M)==['Title','Description','Keywords','References']
assert 'pdftitle={'+meta.split('## Title\n\n')[1].splitlines()[0]+'}' in en
kw=meta.split('## Keywords\n\n')[1].splitlines()[0]
assert 'pdfkeywords={'+kw+'}' in en and len(kw.split(', '))==6
ab=en.split(r'\subhead{Abstract}')[1].split(r'\subhead{The two questions}')[0].strip()
assert ab.replace(r'\ne',' \u2260 ').replace('  ',' ').replace('^2','\u00b2').replace('$','')==meta.split('## Description\n\n')[1].split('\n\n## Keywords')[0]
refs=meta.split('## References\n\n')[1].strip().splitlines()
assert len(refs)==4 and len(set(refs))==4
assert en.count('Okino, K. (2026).')==ja.count('Okino, K. (2026).')==4
assert all(token in en for token in ['Koji Okino','SD Lab LLC','24 December 2026','10.5281/zenodo.25560031','0009-0003-9273-9813'])
for i,line in enumerate(refs,1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line in ja
    body,doi=line[3:].split('DOI ')
    assert '['+str(i)+'] '+body.replace('\u2014','---')+r'\bref{'+doi+'}' in en
print('Matched 42 equations, 6 sections, 4 theorems, metadata, abstract and 4 references.')

def reflect(word,pair):
    perm=str.maketrans('12345','21435')
    names={b:c for c,b in g.BLOCK.items()}
    exchange={c:names[''.join(sorted(b.translate(perm)))] for c,b in g.BLOCK.items()}
    i=word.upper().index('B')
    order=word[:i+1][::-1]+word[i+1:][::-1].swapcase()
    w=''.join(exchange[t.upper()].lower() if t.islower() else exchange[t] for t in order)
    if w[0]=='a':
        w=w.swapcase()
    return w,''.join(sorted(exchange[t] for t in pair))
table=json.loads(read('data/remaining124.json'))
six=json.loads(read('data/remaining127.json'))
assert len(table)==38 and [table.index(row) for row in six]==[0,1,19,22,26,29]
for i,j in [(0,26),(1,19),(22,29)]:
    w,p=g.ORDERS[i]
    assert table[i]==[2,w,p] and table[j]==[2,*reflect(w,p)] and reflect(*table[j][1:])==(w,p)
    start=w.upper().index(p[0])+1
    assert str(i)+r'&\mathtt{'+w+'}&'+p+'&'+p[0]+'&'+(w[start:]+w[:start-1]).upper() in d[1]
for i,tests in g.TESTS.items():
    for j,(c,v) in enumerate(tests):
        assert (str(i) if not j else '')+'&'+'&'.join(map(str,c)) in d[2]
        assert '('+','.join(map(str,v))+')' in d[8]
for T in g.LEFT.values():
    assert all('&'+'&'.join(map(str,row)) in d[7] for row in T)
print('Checked all six input orders, three reflection pairs, seven inequalities and witnesses.')
def listed(t):
    return '('+','.join(map(str,t))+')'
assert r'\deg_W\det L\le\sum_i r_i+\sum_j c_j' in d[18]
assert r'1103 and 1107' in en and r'930 and 935' in en
assert r'1103、1107' in ja and r'930と935' in ja
assert r'W^8-56W^7-184W^6-128W^4+1536W^3+512W^2-4096' in d[19]
assert r'0&0,\ldots,83&J\setminus(Z\cup\{87\})&1393&1182' in d[24]
assert r'1&\{30,\ldots,114\}\setminus\{46\}&J\setminus(Z\cup\{0\})&1534&1288' in d[24]
assert r'2^{1639}\le H_0<2^{1640}' in d[25] and r'2^{1788}\le H_1<2^{1789}' in d[25]
assert r'e_i&'+'&'.join(map(str,ga.exponents)) in d[23] and 'd_i&'+'&'.join(map(str,ga.degrees)) in d[23]
assert r'v^4(v-1)^8(v^2+1)^{555}' in d[28]
assert '691 and 668' in en and '691次と668次' in ja
assert listed(pq.powers) in d[15] and listed(pq.orders) in d[20]
assert r'169,\ 167,\ 160,\ 160,\ 169,\ 169,\ 288,\ 338,\ 680,\ 1352' in d[21]
assert listed(ga.powers) in d[28] and d[29].count('&'+'&'.join(map(str,ga.ranks)))==2
assert r'z^{15}(z+2)^2(z-1)^4(z+1)^8' in d[39] and r'\{s^2,cs,c^2-2s\}' in d[40]
print('Checked degree and exponent lists, selected system sizes, rank pairs and terminal data.')
if len(sys.argv)==2:
    fn=Path(sys.argv[1])
    assert hashlib.sha256(fn.read_bytes()).hexdigest()=='f4c44a9c5bcf3dbcca3e63b8d6e203223b51343420ee3efe022efe3be1c3166c'
    files=['code/'+s+'.py' for s in ('limit','cubics122','rows126','direction126','manifest')]
    files+=['data/remaining124.json','data/remaining127.json']
    files.append('results/cubics122.log')
    with zipfile.ZipFile(fn) as previous:
        common={s for s in previous.namelist() if (root/s).is_file() and previous.read(s)==(root/s).read_bytes()}
        assert common==set(files), sorted(common)
    print('Checked the v3.127 final ZIP digest and all eight byte-identical files.')
else:
    assert len(sys.argv)==1
