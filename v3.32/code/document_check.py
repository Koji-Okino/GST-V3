"""Check the two-language count tables, chart, theorem counts and metadata."""
from model import *
import re

def check():
    tex=(ROOT/'paper.tex').read_text();ja=(ROOT/'PROOF_ja.md').read_text();zen=(ROOT/'ZENODO.md').read_text();result=load('results/verification.json')
    expected=[]
    for a,r in sorted(result['by_a'].items(),key=lambda x:int(x[0])):expected.append((int(a),r.get('matching',0),r.get('2',0),r.get('6',0),r.get('166',0),r.get('impossible',0)))
    section=tex.split(r'\sect{Exact counts and representative profiles}')[1].split(r'\sect{Actual constructions')[0]
    rows=[tuple(map(int,m.groups())) for m in re.finditer(r'^(\d+)&(\d+)&(\d+)&(\d+)&(\d+)&(\d+)\\\\(?:\\midrule)?$',section,re.M)]
    assert rows==expected
    section=ja.split('## 7.')[1].split('## 8.')[0]
    rows=[tuple(map(int,m.groups())) for m in re.finditer(r'^\|(\d+)\|(\d+)\|(\d+)\|(\d+)\|(\d+)\|(\d+)\|$',section,re.M)]
    assert rows==expected
    bars=[tuple(map(int,m.groups())) for m in re.finditer(r'(\d+)/(\d+)/(\d+)/(\d+)',tex)]
    assert bars==[(a,x,y,z) for a,_,x,y,z,_ in expected]
    assert tex.count(r'\key{Theorem ')==2 and tex.count(r'\key{Lemma ')==2 and tex.count(r'\textbf{Figure ')==3
    for s in (tex,ja,zen):assert set(re.findall(r'10\.5281/zenodo\.(\d+)',s))=={'25149712','25149701'}
    for n in ['12,656','10,683','1,962','1,054','593','315','3,500','14,183','17,658','49,016']:
        assert n in tex and n in ja and n in zen,n
    title='One Fixed Background Record Suffices for Every Realizable Count Profile'
    assert title in tex and title in zen
    desc=zen.split('## Description\n\n')[1].split('\n## Keywords')[0]
    assert not any(s in desc.lower() for s in ['claude','chatgpt','gemini','manual','hand-written'])
    print('PASS both count tables, all 13 chart bars, two theorems, two lemmas, three figures and one direct reference')
