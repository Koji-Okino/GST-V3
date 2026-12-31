"""Verify bilingual display alignment and the bibliographic record."""
import limit
import re,hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
en,ja,meta=[(root/n).read_text('utf-8') for n in ('paper.tex','PROOF_ja.md','ZENODO.md')]
eq=re.findall(r'\\\[\n(.*?)\n\\\]',en,re.S)
assert eq==re.findall(r'\$\$\n(.*?)\n\$\$',ja,re.S) and len(eq)==50
assert all(a.endswith(r'\tag{'+str(i)+'}') for i,a in enumerate(eq,1))
assert hashlib.sha256('\n\n'.join(eq).encode()).hexdigest()=='20001c8a848f0b0649c7643e2b17533bb948a46ffd29ed98b53b705361b16486'
assert en.count(r'\sect{')==5 and en.count(r'\section{\textcolor{ink}{\sffamily The two problems}}')==1
assert re.findall(r'^## (\d+)　',ja,re.M)==list('123456')
assert re.findall(r'\\key\{Theorem (\d+)\.\}',en)==list('1234')
assert re.findall(r'\*\*定理(\d+)\.\*\*',ja)==list('1234')
assert en.count(r'\key{Lemma 1.}')==ja.count('**補題1.**')==1
assert 'PREPRINT' in en and 'DRAFT' not in en and '確定版' in ja and '初稿' not in ja
assert '24 December 2026' in en and '2026年12月24日' in ja
assert r'U^\prime=C^\prime-P^2' in en and r'U^\prime=C^\prime-P^2' in ja
assert r'U&=C-t(1-t)D-PS' in eq[44] and r'V&=C-w(1-w)Dz-QS' in eq[44]
assert meta.split('\n\n',1)[0].splitlines()==[
    'Version: v3.129','Publication date: 2026-12-24','Resource type: Preprint',
    'DOI: 10.5281/zenodo.25560048','Creator: Okino, Koji',
    'Affiliation: SD Lab LLC','ORCID: 0009-0003-9273-9813']
assert '10.5281/zenodo.25560048' in en and '10.5281/zenodo.25560048' in ja
assert re.findall(r'^## (.*)$',meta,re.M)==['Title','Description','Keywords','References']
assert 'pdftitle={'+meta.split('## Title\n\n')[1].splitlines()[0]+'}' in en
kw=meta.split('## Keywords\n\n')[1].splitlines()[0]
assert 'pdfkeywords={'+kw+'}' in en and len(kw.split(', '))==6
ab=en.split(r'\subhead{Abstract}')[1].split(r'\section{')[0].strip()
assert ab.replace('^4','⁴').replace('^2','²').replace('$','')==meta.split('## Description\n\n')[1].split('\n\n## Keywords')[0]
refs=meta.split('## References\n\n')[1].strip().splitlines()
assert len(refs)==len(set(refs))==5
for i,line in enumerate(refs,1):
    assert line.startswith(str(i)+'. Okino, K. (2026). ') and line in ja
    body,doi=line[3:].split('DOI ')
    assert '['+str(i)+'] '+body.replace('—','---')+r'\bref{'+doi+'}' in en
print('Matched 50 displays, 6 sections, 4 theorems, 1 lemma, abstract, metadata and 5 references.')

# Optional comparison with the source archives in the order cited in ZENODO.md.
import sys, zipfile
archives = [
    (128, 'cf5e005b8e3aecd128a7b778c505c13ee89997f8a416b6da904f0a976f02928e'),
    (120, '4dfe3fdf2c45a088a98e8b7859ac21cbd59806270cae38da3e769eb50d5248f9'),
    (125, '876bf09e1418eb370c2654c2b4dbf5a5363b24d851013d9a217ca2ac7cc7851e'),
    (124, 'fdec636ea2efd10f8027b6f8a7e0efb5c86e698db7a830a829f43476e62aa2e3'),
    (123, '28445d95237c2b1f814fb57a51d0bd26b0f5b4c910ed54c3c5ce5f08f421b4a2')]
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
            if n==128:
                common={s for s in z.namelist() if (root/s).is_file()
                        and z.read(s)==(root/s).read_bytes()}
                assert common=={'code/limit.py','code/manifest.py'}, sorted(common)
                print('Verified the two files shared with v3.128.')
        if base.is_file():
            break
