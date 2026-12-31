"""Verify the examples, six motion counts, reflection and the numerical bounds."""
import limit
from collections import Counter
import json
from marks import P, E, inputs47, system47, ROOT
from linear import LINEAR, system30
from csv import DictReader
from fractions import Fraction as F

p1,p2,p3,p4,p5=P
assert [x for x in E if not E[x][3]]==list(p1)
assert [x for x in E if not E[x][2]]==list(p2)
assert [x for x in E if E[x][2]==E[x][3]]==list(p3)
rows={w:(e,f) for e,w,f in inputs47()}
assert len(rows)==47
u='011020222'
assert rows[u]==(1,'ILNO')
labels,roots,V,names,rules,eq=system47(1,u,'ILNO')
assert len(V)==53
def entry(v,x,y):
    return v[4+roots.index(x+'1')*len(labels)+labels.index(y)]
def value(v):
    return (-v[1]+v[2]+entry(v,'G','B')+2*entry(v,'G','F')-entry(v,'G','O')
            +entry(v,'M','B')+entry(v,'M','F')-entry(v,'M','I'))
assert Counter(map(value,V))=={0:42,-1:6,-2:5}

def check(tag,plus,minus,rhs=0):
    assert rules[tag]==[plus.count(n)-minus.count(n) for n in names]+[rhs]
check('arrow.BHJLN.BHIMN',[p5],['BHIMN'])
check('arrow.BHIMN.ABFILM',['BHIMN'],[p3])
check('arrow.BHIMN.ILN',['BHIMN'],['ILN'])
check('lower.ILN.IL',['ILN'],list('ILN'),1)
check('transfer.AHIJO.AJLMO.ABFGJO.F',[p4,'F','F'],['AJLMO'])
check('transfer.AJLMO.LNO.FHLO.F',['AJLMO','F','F'],['LNO'])
check('transfer.AJLMO.LNO.LNO.res',['AJLMO','LNO']*2,list('LNO')*4)
h=Counter(x for x in p4 if x in labels)
h.subtract(x for x in p3 if x in labels)
h.update('BFFBF')
h.subtract('OI')
assert h==Counter(B=1,F=2,I=-1,L=-1)
print('Example 011020222: 42 zeros, 6 values -1, 5 values -2. Height comparisons verified.')
for w,t in [('011022220','G1.B'),('101220202','K1.A'),('101220202','G1.F')]:
    e,f=rows[w]
    l,r,v,n,g,a=system30(e,w,f)
    assert len(v)==40 and a[t]==[int(s==t[-1]) for s in n]+[0]*40
    print(w,t,'vanishes on all 40 final columns.')
archived=json.loads((ROOT/'data/linear.json').read_text('ascii'))['101220202']
assert archived=={'equality':{'G1.F':-1},'inequality':{'pos.F':1}}
def table(stem):
    return list(DictReader((ROOT/'results'/(stem+'.tsv')).read_text('ascii').splitlines(),delimiter='\t'))
first,second,keep=map(table,('marks','linear','remaining6'))
assert all(len(k['motion_ABFHIJLNO'])==9 for k in first)
for r in first:
    w=r['motion_ABFHIJLNO']
    assert sum(map(int,w))==10
    assert ''.join(x for x,k in zip('ABFHIJLNO',w,strict=True) if k=='2')==r['full']
def k(r):return r['epsilon'],r['motion_ABFHIJLNO'],r['full']
assert list(map(k,second))==[k(r) for r in first if r['decision']=='retained']
assert keep==[r for r in second if r['decision']=='retained']
for r in keep:
    e,w,f=k(r)
    assert 'H' in f and 'J' in f
    if e=='1':assert len(f)==3 and ('I' in f)^('L' in f)
    if len(f)==4:assert w=='110222200'
    mirror=''.join(w[i] for i in [1,0,2,5,6,3,4,8,7])
    assert rows[mirror][0]==int(e)
    assert (w==mirror)==(e=='0')
print('47 -> 30 -> 6. Both H and J full. Two fixed vectors and two reflection pairs.')
assert 2*7*F(71,70)*F(-289,686)==F(-20519,3430)
assert 14*F(-25,92)*F(-7225,29624)+2*(2-3)*F(-2375,59248)==F(1373625,1362704)
mass=52+2*(3+6-1)
B=(((24*2**4*3-4)*3-4-mass)*3-12-4*3)*3
assert B==30420-2*8*3**2==30276 and mass==68
assert (7*B//2,3*B,9*B//2,10*B,3*B+1)==(105966,90828,136242,302760,90829)
print('New mass 68. B = 30276. Tangent 105966, level one 90828, finite 136242.')
print('Other double 302760. Arc order 90828, modulus exponent 90829.')
