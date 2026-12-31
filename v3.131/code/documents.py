"""Verify bilingual display alignment and the bibliographic record."""
import limit
import re,hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
en,ja,meta=[(root/n).read_text('utf-8') for n in ('paper.tex','PROOF_ja.md','ZENODO.md')]
eq=re.findall(r'\\\[\n(.*?)\n\\\]',en,re.S)
assert eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S) and len(eq)==53
assert all(a.endswith(r'\tag{'+str(i)+'}') for i,a in enumerate(eq,1))
assert hashlib.sha256('\n\n'.join(eq).encode()).hexdigest()=='c9af229862584b964e727c5885a482b1637f5e0721d1278acd78875b1c2a3fd0'
assert en.count(r'\sect{')==4 and en.count(r'\section{\textcolor{ink}{\sffamily The two possible multiplicities}}')==1
assert re.findall(r'^## (\d+)　',ja,re.M)==list('12345')
assert re.findall(r'\\key\{Theorem (\d+)\.\}',en)==list('123')
assert re.findall(r'\*\*定理(\d+)\.\*\*',ja)==list('123')
assert re.findall(r'\\key\{Lemma (\d+)\.\}',en)==list('1')
assert re.findall(r'\*\*補題(\d+)\.\*\*',ja)==list('1')
assert 'PREPRINT' in en and 'DRAFT' not in en and '確定版' in ja and '初稿' not in ja
assert '24 December 2026' in en and '2026年12月24日' in ja
for token in (r'762,6,1',r'(t^4-1)(w^4-1)(t^2-w^2)(t^2w^2-1)',r'R_{60}(-a)',r'H(M)I(M)',r'9/16'):
    assert token in en and token in ja
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.131','Publication date: 2026-12-24','Resource type: Preprint',
    'DOI: 10.5281/zenodo.25560112','Creator: Okino, Koji',
    'Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert '10.5281/zenodo.25560112' in en and '10.5281/zenodo.25560112' in ja
assert re.findall(r'^## (.*)$',meta,re.M)==['Title','Description','Keywords','References']
assert 'pdftitle={'+meta.split('## Title\n\n')[1].splitlines()[0]+'}' in en
kw=meta.split('## Keywords\n\n')[1].splitlines()[0]
assert 'pdfkeywords={'+kw+'}' in en and len(kw.split(', '))==6
ab=en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip()
assert ab.replace('^4','⁴').replace('^2','²').replace('$','')==meta.split('## Description\n\n')[1].split('\n\n## Keywords')[0]
refs=meta.split('## References\n\n')[1].strip().splitlines()
assert len(refs)==len(set(refs))==3
for i,line in enumerate(refs,1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line in ja
    body,doi=line[3:].split('DOI ')
    assert '['+str(i)+'] '+body.replace('—','---')+r'\bref{'+doi+'}' in en
print('Matched 53 displays, 5 sections, 3 theorems, 1 lemma, abstract, metadata and 3 references.')

# Optional verification of the three cited GST distribution archives.
import sys, zipfile
archives = [(123, '28445d95237c2b1f814fb57a51d0bd26b0f5b4c910ed54c3c5ce5f08f421b4a2'), (127, 'f4c44a9c5bcf3dbcca3e63b8d6e203223b51343420ee3efe022efe3be1c3166c'), (130, '2c3f7329c0c693e411a34c005d8f5f902b3eb4b537959c4f783864e47336e392')]
assert len(sys.argv) in (1, 2)
if len(sys.argv)==2:
    base=Path(sys.argv[1])
    for i,(n,sha) in enumerate(archives,1):
        path=base/f'GST_v3.{n}_distribution.zip' if base.is_dir() else base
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
            if n==130:
                common={s for s in z.namelist() if (root/s).is_file()
                        and z.read(s)==(root/s).read_bytes()}
                assert common=={'code/limit.py','code/manifest.py'}, sorted(common)
                print('Verified the two files shared with v3.130.')
        if base.is_file():
            break
