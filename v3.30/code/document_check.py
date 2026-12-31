"""Check manuscript tables, numerical claims and the declared dependency list."""
from graphs import *
from examples import BG,CAP
import re


def check():
    tex=(ROOT/'paper.tex').read_text();ja=(ROOT/'PROOF_ja.md').read_text()
    zenodo=(ROOT/'ZENODO.md').read_text()
    table=[]
    for match in re.finditer(r'^(\d+)&(\d+)&(\d+)&(\d+)&\$\[(\d+),(\d+)\]\$&(\d+)\\\\(?:\\bottomrule)?$',tex,re.M):
        v,p,q,H,l,r,t=map(int,match.groups());table.append((v,p,q,H,l,r,t))
    expected=[]
    for v,p,q in sorted(UNIVERSAL,key=lambda x:(-x[0],x[1])):
        c=case(v,p,q);expected.append((v,p,q,c['H'],min(c['J']),max(c['J']),c['t']))
    assert table==expected
    for values,caption in [(list(CAP),'Position'),([BG[k][0] for k in CAP],'Upper'),
                           ([BG[k][1] for k in CAP],'Lower'),(list(CAP.values()),'Events')]:
        assert caption+'&'+'&'.join(map(str,values))+r'\\' in tex
    assert tex.count(r'\key{Theorem ')==3 and tex.count(r'\key{Lemma ')==1
    assert all(tex.count(r'\textbf{Figure '+str(k)+'.}')==1 for k in (1,2,3))
    assert r'2b\ge a+e+2,\qquad 2c\ge42-a+f' in tex
    assert r'2b\ge a+e+2,\qquad 2c\ge42-a+f' in ja
    counts=['4,057,772','45,050','225,532','5,520','1,304,064','1,370,754','12,656']
    for number in counts:assert number in tex and number in ja
    assert r'$(41,42)$' in tex and r'$(39,43)$' in tex
    assert r'$C_{1,3}=4$' in tex and r'$C_{4,1}=5$' in tex
    own='10.5281/zenodo.25149690';references=['25125078','25125092','25149677']
    for text in (tex,ja,zenodo):
        assert own in text
        assert all('10.5281/zenodo.'+r in text for r in references)
        assert set(re.findall(r'10\.5281/zenodo\.(\d+)',text))==set(references+['25149690'])
    print('PASS manuscript: 20 local-pair rows, four background rows, counts, probes and three references')


if __name__=='__main__':check()
