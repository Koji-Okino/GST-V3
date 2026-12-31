"""Compare both manuscript tables and the TikZ drawing to distributed data."""
from pathlib import Path
import re, sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from intervals import *
tex=(ROOT/'paper.tex').read_text(encoding='utf-8')
ja=(ROOT/'PROOF_ja.md').read_text(encoding='utf-8')
z=(ROOT/'ZENODO.md').read_text(encoding='utf-8')
c=read('data/census.json')
assert all('10.5281/zenodo.25124149' in s for s in (tex,ja,z))
assert re.findall(r'10\.5281/zenodo\.\d+',z)==re.findall(r'10\.5281/zenodo\.\d+',tex)[-6:]
assert z.split('## Title\n\n')[1].splitlines()[0] in tex
assert z.split('## Keywords\n\n')[1].splitlines()[0] in tex
def cleaned(s):
    return s.strip().replace('$','').replace(',','').replace('--','-').replace('—','-')
en=[]
for part in tex.split(r'\begin{tabular}')[1:]:
    rows=part.split(r'\end{tabular}')[0].splitlines()[2:]
    en.append([[cleaned(x) for x in row.split('\\\\')[0].split('&')] for row in rows if '&' in row])
jp=[]
for block in ja.split('\n\n'):
    if block.startswith('|'):
        jp.append([[cleaned(x) for x in row.split('|')[1:-1]] for row in block.splitlines()[2:]])
assert (len(en),len(jp))==(8,7)
def both(n,t):
    assert en[n]==t and jp[n]==t,(n,t,en[n],jp[n])
pos=[i for i in range(65) if any(LOW[t[i]] for t in TOP.values())]
both(0,[[name]+[str(old.CAPS.index(MASKS[TOP[name][i]])) if LOW[TOP[name][i]] else '-' for i in pos] for name in NAMES])
def polynomial(coeffs):
    return '+'.join(('' if c==1 else str(c))+'x^'+str(i) for i,c in enumerate(coeffs) if c)
def term(n,k):
    return polynomial([0]*k+[n])
classes=Counter()
for row in read('data/bridges.json'):
    sides=sorted((len(a)-1,n) for a,n in zip(row['sides'],row['chain_counts']))
    classes[row['size'],tuple(sides)]+=1
table=[]
for (kind,((a,b),(d,e))),n in sorted(classes.items()):
    table.append([str(kind),str(n),term(b,a),term(e,d),str(b*e)])
both(1,table)
rules=c['concrete_rules']
r=rules['by_kind']
assert [t[1] for t in jp[2]]==[str(r[k]) for k in ('swap','4','6','7','8','14')]
for line in en[2]:
    for k,v in zip(line[::2],line[1::2]):
        assert int(v)==r['swap' if k=='Exchange' else k.split()[-1]]
for key in ('exponent_2','exponent_3','total','unequal'):
    value=format(rules[key],',')
    assert value in tex.replace('{,}',',') and value in ja
assert en[3][:-1]==[['Cap '+str(i),str(c['cap_rows'][i]['intervals']),*map(str,c['cap_rows'][i]['spread'])] for i in (0,5,6)]
assert all(row[1:]==j[1:] for row,j in zip(en[3],jp[3],strict=True))
assert en[3][-1][1:]==list(map(str,[len(PAIRS)]+[sum(d==i for m,d in STATS.values()) for i in range(3)]))
both(4,[[str(i)]+[str(c[k]['union']['spread'][i]) for k in ('all','terminal')] for i in range(4)])
for key in ('all','terminal'):
    data=c[key]['union']
    assert format(data['count'],',') in ja and format(data['count'],',') in tex.replace('{,}',',')
    for d in range(4):
        ms=[m for m,h,n in data['by_minimum_and_spread'] if h==d and n]
        assert ms==list(range(min(ms),max(ms)+1))
        assert f'{min(ms)}--{max(ms)}' in tex.replace('$','') and f'{min(ms)}\uFF5E{max(ms)}' in ja
both(5,[[n,*map(str,row['spread']),str(row['count'])] for n,row in sorted(c['terminal']['sources'].items())])
for i,(n,a) in enumerate(zip(NAMES,([6],[6,7],[7,8,9]))):
    for j,b,expected in [(6,443,a),(7,299,[5,6])]:
        assert [k for k,x in enumerate(poly(TOP[n][j],b)) if x]==expected
assert [i for i,n in enumerate(old.S[old.CAPS[7]]) if n]==[2,6]
for (a,b),line in zip([(349,299),(571,530),(571,443)],en[6],strict=True):
    assert line==[str(a)+r'\to'+str(b),polynomial(poly(a,b))]
    assert ('p_{%d,%d}='%(a,b))+line[1] in ja.replace('&','')
for i,case in enumerate(['spread','terminal']):
    a=read('examples/'+case+'_short.json')
    m=a['minimum']
    vals=a['history_coefficients'][m:]
    assert jp[6][i]==['\u3001'.join(map(str,a['end'][6:8])),str(m),*map(str,vals)]
    for j in [0,1]:
        s=en[7][2*i+j]
        assert s[0]==('' if j else ''.join(map(str,a['end'][6:8])))
        assert list(map(int,s[1:]))==[m+j,vals[j],m+j+2,vals[j+2]]
print('PASS eight English and seven Japanese tables, witness lengths, ranges and rule totals')
Vdata=read('data/vertices.json')
sets=[set(r['cells']) for r in Vdata]
nodes=re.findall(r'\(v(\d+)\) at \(\d+,\d+\) \{(\d+)\}',tex)
assert len(nodes)==20 and all(s==t for s,t in nodes)
edges=[]
for line in tex.splitlines():
    if line.startswith('\\draw['):
        ids=list(map(int,re.findall(r'\(v(\d+)\)',line)))
        edges+=list(zip(ids,ids[1:]))
    if line.startswith('\\foreach'):
        edges.extend((int(a),int(b)) for a,b in re.findall(r'(\d+)/(\d+)',line))
graph=set()
expected=[]
for a,b in [(565,530),(349,299)]:
    part={i for i,x in enumerate(sets) if sets[b]<=x<=sets[a]}
    graph.update(part)
    expected.extend((i,j) for i in part for j in Vdata[i]['covers'] if j in part)
assert sorted(edges)==sorted(expected) and graph==set(int(x) for x,_ in nodes)
print('PASS Figure 1:',len(nodes),'vertices and',len(edges),'cover edges')

