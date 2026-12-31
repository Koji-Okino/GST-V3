"""Verify bilingual display alignment and the bibliographic record."""
import limit
import re,hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
en,ja,meta=[(root/n).read_text('utf-8') for n in ('paper.tex','PROOF_ja.md','ZENODO.md')]
eq=re.findall(r'\\\[\n(.*?)\n\\\]',en,re.S)
assert eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S) and len(eq)==63
assert all(a.endswith(r'\tag{'+str(i)+'}') for i,a in enumerate(eq,1))
assert hashlib.sha256('\n\n'.join(eq).encode()).hexdigest()=='105bfb5446024d711622c52c1021ef01a1f5bb2f4e63d2fc8293e512cea84ee3'
assert en.count(r'\sect{')==4 and en.count(r'\section{\textcolor{ink}{\sffamily How many pairs must be nonreal?}}')==1
assert re.findall(r'^## (\d+)　',ja,re.M)==list('12345')
assert re.findall(r'\\key\{Theorem (\d+)\.\}',en)==list('123')
assert re.findall(r'\*\*定理(\d+)\.\*\*',ja)==list('123')
assert 'PREPRINT' in en and '確定版' in ja
assert '24 December 2026' in en and '2026年12月24日' in ja
for token in ('35-6=29','860-98-156-8-4-4=590',r'3\cdot590=1770','(7397,1176,6221)','1185','980','590/2=295'):
    assert token in en and token in ja
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.134','Publication date: 2026-12-24','Resource type: Preprint',
    'DOI: 10.5281/zenodo.25560176','Creator: Okino, Koji',
    'Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert '10.5281/zenodo.25560176' in en and '10.5281/zenodo.25560176' in ja
assert re.findall(r'^## (.*)$',meta,re.M)==['Title','Description','Keywords','References']
assert 'pdftitle={'+meta.split('## Title\n\n')[1].splitlines()[0]+'}' in en
kw=meta.split('## Keywords\n\n')[1].splitlines()[0]
assert 'pdfkeywords={'+kw+'}' in en and len(kw.split(', '))==6
ab=en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip()
assert ab.replace('$','').replace(chr(92),'')==meta.split('## Description\n\n')[1].split('\n\n## Keywords')[0]
refs=meta.split('## References\n\n')[1].strip().splitlines()
assert len(refs)==len(set(refs))==5
for i,line in enumerate(refs[:4],1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line in ja
    body,doi=line[3:].split('DOI ')
    assert '['+str(i)+'] '+body.replace('—','---')+r'\bref{'+doi+'}' in en
link='https://doi.org/10.1007/BF01075595'
assert refs[4].startswith('5. Bernshtein, D. N. (1975). ') and refs[4].endswith(link)
assert refs[4].replace(link,'['+link+']('+link+')') in ja
assert '[5] '+refs[4][3:].replace('–','--').replace(link,r'\url{'+link+'}') in en
print('Matched 63 displays, 5 sections, 3 theorems, abstract, metadata and 5 references.')

# Optional comparison with the cited GST distributions.
import sys, zipfile
archives = [(119, '6d58e503ab689aab181d8c42a62869d48547d7e5dc0fef899ed239b5f6d201a3'), (130, '2c3f7329c0c693e411a34c005d8f5f902b3eb4b537959c4f783864e47336e392'), (131, '389ab4edc529f709963eabb70e21b39c1c1a1c759cb0dd4956617d3f6f83ffe5'), (133, '1f2e7b8869148fee0a958170b04b2240b3a1bf7a27e5531121af09fa3e2ca732')]
assert len(sys.argv) in (1, 2)
if len(sys.argv)==2:
    base=Path(sys.argv[1])
    for i,(n,sha) in enumerate(archives,1):
        path=base/f'GST_v3.{n}_distribution.zip' 
        assert hashlib.sha256(path.read_bytes()).hexdigest()==sha, path
        with zipfile.ZipFile(path) as z:
            record=z.read('ZENODO.md').decode('utf-8')
            title=record.split('## Title\n\n')[1].splitlines()[0]
            doi=re.search(r'^DOI: (.+)$',record,re.M)[1]
            assert refs[i-1]==f'{i}. Okino, K. (2026). {title}. SD Lab LLC. DOI {doi}'
            sums={name:h for h,name in (s.split('  ') for s in
                  z.read('SHA256SUMS.txt').decode('utf-8').splitlines())}
            assert set(sums)==set(z.namelist())-{'SHA256SUMS.txt'}
            for name,h in sums.items():
                assert hashlib.sha256(z.read(name)).hexdigest()==h, name
            print(f'[{i}] v3.{n} archive, {len(sums)} digests, title and DOI match.')
            if n==119:
                assert z.read('data/orbits.tsv')==(root/'data/orbits119.tsv').read_bytes()
                import csv, simple134
                data=z.read('data/survivors.txt').decode('ascii').splitlines()
                assert len(data)==48
                for row in csv.DictReader(z.read('data/orbits.tsv').decode('ascii').splitlines(),delimiter='\t'):
                    w=row['word']
                    rev=w[0]+w[:0:-1].swapcase()
                    orbit={w,rev,simple134.reflect(w),simple134.reflect(rev)}
                    original={data[int(i)-1] for i in row['rows'].split(',')}
                    assert {row['profile']+' '+a for a in orbit}==original
                print('Odd orbit table and all 48 original orders match.')
            if n==130:
                assert 'Bernshtein' in record and link in record
            if n==133:
                assert z.read('data/orders133.json')==(root/'data/orders133.json').read_bytes()
                formulas=re.findall(r'\\\[\n(.*?)\n\\\]',z.read('paper.tex').decode(),re.S)
                def body(line):return line.split(r'\tag{')[0].strip()
                pairs=[(i,i) for i in (1,2,3,6)]+[(j+4,j) for j in range(17,22)]+[(27,22)]
                pairs+=[(39,36)]+[(j+2,j) for j in range(38,42)]
                assert all(body(eq[h-1])==body(formulas[t-1]) for h,t in pairs)
                print('52 inherited candidates and',len(pairs),'inherited displays agree.')
                common=sorted(s for s in z.namelist() if (root/s).is_file() and z.read(s)==(root/s).read_bytes())
                print('Unchanged files at matching paths',common)
