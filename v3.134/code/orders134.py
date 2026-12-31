"""Check the real-root corollaries, printed tables and certificate sensitivity."""
import limit
from pathlib import Path
from collections import Counter
from itertools import permutations,groupby
import csv, json, re
import simple134 as core
import second134

root=Path(__file__).resolve().parents[1]
def get(name):
    return json.loads((root/'data'/f'{name}.json').read_text('ascii'))
eq=re.findall(r'\\\[\n(.*?)\n\\\]',(root/'paper.tex').read_text('utf-8'),re.S)
letters=core.quadratic
profile={s:1+(a in letters) for a,s in core.blocks.items()}
def permute(p,s):
    return ''.join(sorted(p[int(i)-1] for i in s))
autos=[''.join(p) for p in permutations('12345') if
       {permute(p,s):d for s,d in profile.items()}==profile]
assert autos==['12345','21435']
print('Profile automorphisms',*autos)
def simple_types(w):
    return {c for c in letters if w.upper().count(c)==2}
def check_set(S):
    assert len(S)<=2 and 7-len(S)>=5
    if len(S)==2:
        assert all('5' in permute(p,core.blocks[c]) for p in autos for c in S)
with (root/'data/orbits119.tsv').open() as fh:
    seeds=list(csv.DictReader(fh,delimiter='\t'))
ids=[]; words={}; expanded=set()
for row in seeds:
    w=row['word']
    # Reversing direction while fixing A changes the lift of every other mark.
    rev=w[0]+w[:0:-1].swapcase()
    orbit={w,rev,core.reflect(w),core.reflect(rev)}
    assert len(orbit)==int(row['size']) and expanded.isdisjoint(orbit)
    expanded.update(orbit)
    for word in orbit:
        assert simple_types(word)<=set('ILNO')
        check_set(simple_types(word))
    words[int(row['representative'])]=w
    ids.extend(map(int,row['rows'].split(',')))
    assert len(row['rows'].split(','))==int(row['size'])
    assert all(w.upper().count(c) in ([0,2] if c in letters else [1]) for c in core.blocks)
    assert simple_types(w)<=set('ILNO')
    check_set(simple_types(w))
    assert len(w)<=9
assert len(expanded)==48 and len(words)==14 and sorted(ids)==list(range(1,49))
print('Expanded 14 disjoint orbits to 48 odd orders. Each has at most two quadratic types.')
orig=get('orders133')
surv=get('orders134')
certs=get('simple134')
assert len(set(map(tuple,orig)))==len(orig)==52
assert Counter(len(w) for _,w,_ in orig)=={6:12,8:36,10:4}
for i,w,d in orig:
    assert w.upper().count(d)==1 and d in letters
    j=w.upper().index(d)
    assert w[:j]+w[j+1:]==words[i]
for i,w,d in surv:
    check_set(simple_types(w)|{d})
    assert len(w) in (6,8) and len(w)+1<=9
    if d in 'HJ':assert len(w)==6
assert len(surv)==len({w for _,w,_ in surv})==35
assert set(map(tuple,surv))==set(map(tuple,orig))-{tuple(a[:3]) for a in certs}
assert re.findall(r'\\mathtt\{([A-Za-z]+)\}',eq[18])==[w for _,w,_ in surv]
for i,group in groupby(surv,lambda a:a[0]):
    cells=[w for _,w,_ in group]
    assert (str(i)+'&'+r'\mathtt{'+cells[0]+'}') in eq[18]
for n in [6,8,10]:
    counts=Counter(d for _,w,d in surv if len(w)==n)
    assert '&'.join(map(str,[n]+[counts[c] for c in letters]+[sum(counts.values())])) in eq[19]
    print('Survivors',n,'marks',sum(counts.values()))
pairs={tuple(sorted((w,core.reflect(w)))) for _,w,d in surv if core.reflect(w) in {y for _,y,_ in surv}}
assert len(pairs)==6 and {w for x in pairs for w in x}=={w for i,w,_ in surv if i==2}
assert len({w for x in pairs for w in x})==12
print('Six disjoint pairs at seed 2. Class bound 29. At least five nonreal pairs in both cases.')
counts=Counter()
assert len(certs)==17
assert re.findall(r'\\mathtt\{([A-Za-z]+)\}',eq[17])==[w for _,w,*_ in certs]
for r,w,d,k,s,c in certs:
    v=core.check(w,d,k,s,c)
    counts.update(dict(enumerate(v)))
    assert '&'.join(map(str,[r,r'\mathtt{'+w+'}',k,*v])) in eq[17]
    changed=[[c[0][0],c[0][1]+1],*c[1:]]
    for verify in (core.check,second134.check):
        try:verify(w,d,k,s,changed)
        except AssertionError:pass
        else:raise AssertionError('Damaged certificate accepted')
assert [counts[i] for i in range(3)]==[1185,980,19]
peak=max(abs(a) for *_,c in certs for _,a in c)
assert str(peak)+'.' in eq[16]
print('Printed tables and maximum weight match. Both verifiers reject all 17 altered weights.')
