"""Verify bilingual display alignment and the bibliographic record."""
import limit
import re,hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
en,ja,meta=[(root/n).read_text('utf-8') for n in ('paper.tex','PROOF_ja.md','ZENODO.md')]
eq=re.findall(r'\\\[\n(.*?)\n\\\]',en,re.S)
assert eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S) and len(eq)==64
assert all(a.endswith(r'\tag{'+str(i)+'}') for i,a in enumerate(eq,1))
assert hashlib.sha256('\n\n'.join(eq).encode()).hexdigest()=='a4ee526fe256220f4240ab57de6254fb403013a063fa2571a9f12bee45bb9f6c'
assert en.count(r'\sect{')==5 and en.count(r'\section{\textcolor{ink}{\sffamily Two questions about the split roots}}')==1
assert re.findall(r'^## (\d+)　',ja,re.M)==list('123456')
assert re.findall(r'\\key\{Theorem (\d+)\.\}',en)==list('1234')
assert re.findall(r'\*\*定理(\d+)\.\*\*',ja)==list('1234')
assert re.findall(r'\\key\{Lemma (\d+)\.\}',en)==list('123')
assert re.findall(r'\*\*補題(\d+)\.\*\*',ja)==list('123')
assert 'PREPRINT' in en and '確定版' in ja
assert 'DRAFT' not in en and '初稿' not in ja
assert '[4, Theorems A and B]' in en and '[4, 定理A・B]' in ja
assert '[4, Theorem A]' in en and '[4, 定理A]' in ja
assert '24 December 2026' in en and '2026年12月24日' in ja
for token in (r'860-98=762',r'762',r'381',r'2286'):
    assert token in en and token in ja
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.130','Publication date: 2026-12-24','Resource type: Preprint',
    'DOI: 10.5281/zenodo.25560087','Creator: Okino, Koji',
    'Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert '10.5281/zenodo.25560087' in en and '10.5281/zenodo.25560087' in ja
assert re.findall(r'^## (.*)$',meta,re.M)==['Title','Description','Keywords','References']
assert 'pdftitle={'+meta.split('## Title\n\n')[1].splitlines()[0]+'}' in en
kw=meta.split('## Keywords\n\n')[1].splitlines()[0]
assert 'pdfkeywords={'+kw+'}' in en and len(kw.split(', '))==6
ab=en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip()
assert ab.replace('^4','⁴').replace('^2','²').replace('$','')==meta.split('## Description\n\n')[1].split('\n\n## Keywords')[0]
refs=meta.split('## References\n\n')[1].strip().splitlines()
assert len(refs)==len(set(refs))==4
for i,line in enumerate(refs[:3],1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line in ja
    body,doi=line[3:].split('DOI ')
    assert '['+str(i)+'] '+body.replace('—','---')+r'\bref{'+doi+'}' in en
assert refs[3]=='4. Bernshtein, D. N. (1975). The number of roots of a system of equations. Functional Analysis and Its Applications, 9(3), 183–185. https://doi.org/10.1007/BF01075595'
assert refs[3] in ja
assert '[4] '+refs[3][3:].replace('–','--').replace('https:',r'\url{https:')+'}' in en
print('Matched 64 displays, 6 sections, 4 theorems, 3 lemmas, abstract, metadata and 4 references.')

# Optional verification of the three cited GST distribution archives.
import sys, zipfile
archives = [
    (129, 'dfb3ba20808435f6d45e0594c24ad41bf3f963d65c6bb4eba9330a449a2f93a3'),
    (128, 'cf5e005b8e3aecd128a7b778c505c13ee89997f8a416b6da904f0a976f02928e'),
    (125, '876bf09e1418eb370c2654c2b4dbf5a5363b24d851013d9a217ca2ac7cc7851e')]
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
            if n==129:
                common={s for s in z.namelist() if (root/s).is_file()
                        and z.read(s)==(root/s).read_bytes()}
                assert common=={'code/limit.py','code/manifest.py'}, sorted(common)
                print('Verified the two files shared with v3.129.')
        if base.is_file():
            break
