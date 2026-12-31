"""Verify bilingual display alignment and the bibliographic record."""
import limit
import re,hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
en,ja,meta=[(root/n).read_text('utf-8') for n in ('paper.tex','PROOF_ja.md','ZENODO.md')]
eq=re.findall(r'\\\[\n(.*?)\n\\\]',en,re.S)
assert eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S) and len(eq)==60
assert all(a.endswith(r'\tag{'+str(i)+'}') for i,a in enumerate(eq,1))
assert hashlib.sha256('\n\n'.join(eq).encode()).hexdigest()=='a2496b6d8fa462b44f0b0ff635d1bd685de77792ab0f6f3da987eb6e2a488850'
assert en.count(r'\sect{')==4 and en.count(r'\section{\textcolor{ink}{\sffamily The remaining multiplicity question}}')==1
assert re.findall(r'^## (\d+)　',ja,re.M)==list('12345')
assert re.findall(r'\\key\{Theorem (\d+)\.\}',en)==list('123')
assert re.findall(r'\*\*定理(\d+)\.\*\*',ja)==list('123')
assert re.findall(r'\\key\{Lemma (\d+)\.\}',en)==list('1')
assert re.findall(r'\*\*補題(\d+)\.\*\*',ja)==list('1')
assert r'\rhead{\sffamily\small\color{ink}PREPRINT}' in en
assert ja.splitlines()[2].startswith('確定版　沖野浩二　SD Lab LLC　')
assert '24 December 2026' in en and '2026年12月24日' in ja
for token in (r'73-13=60',r'860-98-28=734',r'3\cdot734=2202',r'(2301,2765)',r'd(d-1)^{134}(d-2)^{123}(d^2-3d+1)^{66}'):
    assert token in en and token in ja
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.132','Publication date: 2026-12-24','Resource type: Preprint',
    'DOI: 10.5281/zenodo.25560129','Creator: Okino, Koji',
    'Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert '10.5281/zenodo.25560129' in en and '10.5281/zenodo.25560129' in ja
assert re.findall(r'^## (.*)$',meta,re.M)==['Title','Description','Keywords','References']
assert 'pdftitle={'+meta.split('## Title\n\n')[1].splitlines()[0]+'}' in en
kw=meta.split('## Keywords\n\n')[1].splitlines()[0]
assert 'pdfkeywords={'+kw+'}' in en and len(kw.split(', '))==6
ab=en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip()
assert ab.replace('$','')==meta.split('## Description\n\n')[1].split('\n\n## Keywords')[0]
refs=meta.split('## References\n\n')[1].strip().splitlines()
assert len(refs)==len(set(refs))==4
for i,line in enumerate(refs[:3],1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line in ja
    body,doi=line[3:].split('DOI ')
    assert '['+str(i)+'] '+body.replace('—','---')+r'\bref{'+doi+'}' in en
link='https://doi.org/10.1007/BF01075595'
assert refs[3].startswith('4. Bernshtein, D. N. (1975). ') and refs[3].endswith(link)
assert refs[3].replace(link,'['+link+']('+link+')') in ja
assert '[4] '+refs[3][3:].replace('–','--').replace(link,r'\url{'+link+'}') in en
print('Matched 60 displays, 5 sections, 3 theorems, 1 lemma, abstract, metadata and 4 references.')

# Optional comparison with the cited GST distributions.
import sys, zipfile
archives = [(123, '28445d95237c2b1f814fb57a51d0bd26b0f5b4c910ed54c3c5ce5f08f421b4a2'), (130, '2c3f7329c0c693e411a34c005d8f5f902b3eb4b537959c4f783864e47336e392'), (131, '389ab4edc529f709963eabb70e21b39c1c1a1c759cb0dd4956617d3f6f83ffe5')]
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
            if n==123:
                from single132 import base as seeds
                table=z.read('data/orbits.tsv').decode().splitlines()
                assert {int(s.split('\t')[0]):s.split('\t')[2] for s in table[1:]}==seeds
                print('All fourteen seed words match the orbit table.')
            if n==130:
                assert refs[3] in record
            if n in (130,131):
                formulas=re.findall(r'\\\[\n(.*?)\n\\\]',z.read('paper.tex').decode(),re.S)
                def body(line):return line.split(r'\tag{')[0].strip()
                for here,there in ([(44,53),(45,54)] if n==130 else [(1,1),(2,2),(29,34),(30,35),(31,36),(32,37),(42,53)]):
                    expect=body(formulas[there-1])
                    if n==130: expect=expect.replace(' d&',' d_0&').replace('+dX','+d_0X')
                    assert body(eq[here-1])==expect,here
                print('Inherited displays checked for v3.'+str(n)+'.')
            if n==131:
                common={s for s in z.namelist() if (root/s).is_file()
                        and z.read(s)==(root/s).read_bytes()}
                assert common=={'code/limit.py','code/manifest.py'}, sorted(common)
                print('Verified the two files shared with v3.131.')

