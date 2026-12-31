"""Run fault-injection checks on temporary copies, never altering the archive."""
from copy import deepcopy
import json
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from rebuild import ROOT
from pathlib import Path
import certificate
import second
from collections import Counter
from itertools import combinations

if not __debug__:
    raise RuntimeError('Enable assertions')
count=0

def check_derivative_signs():
    """Recover (16) by moving inward from both visible endpoints."""
    labels = '12345'
    splits = dict(zip('ABCDEFGHIJKLMNO', list(labels) +
                      [''.join(e) for e in combinations(labels, 2)]))
    cases = Counter()
    affected = set()
    for line in (ROOT / 'data/certificates.jsonl').read_text().splitlines():
        number, profile, word, _, _, terms = json.loads(line)
        n = len(word)
        for term in terms:
            if term[0] != 'D':
                continue
            _, j, q, _ = term
            g = second.gradient(q, word[j].upper())
            a, b = (i for i, x in enumerate(g) if x)
            assert g[a] == -g[b]

            def side(c):
                group = splits[c.upper()]
                return int(labels[a] in group) - int(labels[b] in group)

            visible = {i: side(c) * (-1)**c.islower()
                       for i, c in enumerate(word) if side(c)}
            assert j not in visible and visible
            degree = 9 - sum(int(d) for c, d in zip(splits, profile) if not side(c))
            pts = list(visible)
            forced = sum(visible[l] * (-1)**(((r-l-1) % n) + (l >= r)) != visible[r]
                         for l, r in zip(pts, pts[1:] + pts[:1]))
            assert forced == degree
            left = min(pts, key=lambda i: (j-i) % n)
            right = min(pts, key=lambda i: (i-j) % n)
            # The forward count includes j. The backward count stops just after j.
            raw = visible[left] * (-1)**((j-left) % n)
            forward = raw * (-1)**(left > j)
            backward = visible[right] * (-1)**(((right-j-1) % n) + (right < j))
            assert forward == backward
            factor = g[a] * (-1)**(j + word[j].islower())
            assert factor * backward > 0
            assert (factor * raw < 0) == (left > j)
            if left > j:
                affected.add(number)
            cases['before' if left > j else 'after' if right < j else 'outside'] += 1
    assert cases == {'before': 34, 'after': 16, 'outside': 46}
    assert affected == {5, 6, 178, 200, 254, 452, 463}
    print('D signs from both ends: 96/96. Cut before anchor: 34, after: 16, outside: 46.')
    print('Without the correction: 62/96 positive. Affected lines:', *sorted(affected))

def execute(script, where):
    proc=subprocess.run([sys.executable,'-B','code/'+script+'.py'],cwd=where,
                        capture_output=True,text=True)
    return proc.returncode,proc.stderr

def mutate(file,old,new,required,driver='run'):
    global count
    with TemporaryDirectory() as base:
        p=Path(base)/'copy'
        shutil.copytree(ROOT,p,ignore=shutil.ignore_patterns('__pycache__'))
        f=p/file
        data=f.read_text(encoding='utf-8')
        assert old in data and old!=new
        f.write_text(data.replace(old,new,1),encoding='utf-8')
        ret,err=execute(driver,p)
        assert ret and 'AssertionError' in err and required in err,(file,required,err)
    count+=1
    print('Detected:',file,required)

def challenge(name,terms,reason):
    global count
    p,w,d=row[1:4]
    try:
        certificate.check(p,w,d,terms)
    except AssertionError:
        pass
    else:
        raise RuntimeError('Direct check accepted '+name)
    try:
        second.verify(p,w,d,terms)
    except ValueError as error:
        assert str(error)==reason, str(error)
    else:
        raise RuntimeError('Polarization check accepted '+name)
    count+=1
    print('Both verifiers rejected:',name)

for script in ('run','documents'):
    assert execute(script,ROOT)==(0,'')
print('Both unmodified controls passed.')
check_derivative_signs()
row=json.loads((ROOT/'data/certificates.jsonl').read_text().splitlines()[0])
terms=row[-1]
assert row[0]==5 and row[2]=='ABillMfOg'
assert certificate.check(*row[1:4],terms)==8 and second.verify(*row[1:4],terms)
q=deepcopy(terms)
q[0][2][0]+=1
challenge('nonvanishing hidden value',q,'hidden value')
d=deepcopy(terms)
term=next(t for t in d if t[0]=='D')
term[2]=[-x for x in term[2]]
challenge('reversed derivative sign',d,'wrong tangent orientation')
c=deepcopy(terms)
c[-1][-1]*=-1
challenge('negative crossing weight',c,'crossing weight')
v=deepcopy(terms)
v[-1][1],v[-1][2]=v[-1][2],v[-1][1]
challenge('unordered crossing',v,'crossing order')
y=deepcopy(terms)
y[0][-1]=[2,2]
challenge('omitted cubic index',y,'invalid simple index')
y[0][-1]=[4,4]
challenge('diagonal variable',y,'diagonal variable')
challenge('unbalanced sum',terms[:-1],'positive coefficient')
challenge('empty sum',[],'trivial equality')
mutate('data/survivors.txt','ABillMfOg','AbillMfOg','hashlib.sha256')
mutate('data/certificates.jsonl','[5,36]','[5]','assert targets==')
mutate('code/hand.py','2:(-1,0,0,1','2:(-1,0,0,2','assert all(dot')
mutate('code/certificate.py','k-i+(k>=n)','k-i','assert scale*tangents')
mutate('code/arcs.py',"s.count('M')==2","s.count('M')==3","assert positive==")
mutate('code/bridge.py','"abTTbQQaT"','"abTTQQbaT"','assert passing ==')
mutate('results/index.txt','product-5','product-6','AssertionError: index')
mutate('results/survivors.txt','AbNhLcKgLNf','AbNhLcKglnf','AssertionError: survivors')
mutate('PROOF_ja.md',r'\tag{13}',r'\tag{14}','assert eq==','documents')
mutate('PROOF_ja.md','| 322 | 100 | 222 |','| 322 | 101 | 221 |',"' | '.join(cells)",'documents')
mutate('ZENODO.md','25384283','25384284','head.splitlines()','documents')
assert count==19
print('Fault injections detected:',count,'of 19.')
