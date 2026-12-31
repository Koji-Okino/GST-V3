"""Derive all cofactor supports from indicators, then test signs by monotonicity."""
import limit
from pathlib import Path
from itertools import combinations, combinations_with_replacement
from functools import cache
from math import prod
from csv import DictReader

root=Path(__file__).resolve().parents[1]
dirs=dict(zip('ABFGHIJKLMNO',['1','2','12','13','14','234','23','24','134','34','124','123'],strict=True))
dirs['q']=dirs['F']
sums=['1','2','124','123','13','24','12','34','134','234','3','4']
mult=[1,1,2,2,1,1,1,1,2,2,1,1]
def sg(x):return (x>0)-(x<0)
def j(c,d):return len(set(dirs[c]).intersection(sums[d]))
supp=[''.join(c for c in 'qGHIJKLNO' if j(c,d)==mult[d]) for d in range(12)]
lead=[j('M',d)-mult[d] for d in range(12)]
assert lead==[-1,-1,-1,-1,0,0,-1,1,0,0,0,0]
for d,word in enumerate(supp):
    assert sum(1+(c not in 'qGK') for c in word)+(lead[d]==0)==10
    assert ('q' in word)==(d<6)
print('Finite products in (7), in row order:',*supp)
@cache
def singleton(c,val):
    return sorted({tuple(sg(4*j(c,d)*val-mult[d]*u) for d in range(12))
                   for u in range(-6,7)})
def rising(a):
    return a.count(0)<=1 and all(x<=y for x,y in zip(a,a[1:]))
def viable(a,d):
    if lead[d]:
        return rising(a if lead[d]>0 else a[::-1])
    return not any(a) or rising(a) or rising(a[::-1])
@cache
def enumerate_order(w):
    n=len(w)
    def vs(word,k):
        # The product is evaluated away from its own simple roots.
        return (-1)**sum(x in word for x in w[k+1:])
    if vs('AIOBLN',w.index('q'))!=1:return []
    vals=[]
    for k,c in enumerate(w):
        if '3' in dirs[c]: vals.append(vs('ABHKN',k))
        elif '4' in dirs[c]: vals.append(vs('ABGJO',k))
        elif '1' in dirs[c]: vals.append(-vs('BHJLN',k))
        else: vals.append(-vs('AHIJO',k))
    ts={tuple(sg((2*k-x)*(2*k-y)) for k in range(n))
        for x,y in combinations_with_replacement(range(-1,2*n),2)}
    factors=[[vs(word,k) for k in range(n)] for word in supp]
    out=[]
    for T in ts:
        if not T[w.index('G')]*T[w.index('K')]: continue
        td=[x*y for x,y in zip(T,vals)]
        for delta in (-1,0,1):
            checks=[]
            for d in range(12):
                v=[]
                for k,c in enumerate(w):
                    if c in 'AB':v.append((k,c))
                    elif c=='q' and d<6:v.append((k,delta*factors[d][k]))
                    elif c not in supp[d]:
                        v.append((k,sg(j(c,d)-mult[d])*td[k]*factors[d][k]))
                if not viable([x for k,x in v if type(x)==int],d):break
                checks.append(v)
            else:
                for ia,sa in enumerate(singleton('A',td[w.index('A')])):
                    for ib,sb in enumerate(singleton('B',td[w.index('B')])):
                        if all(viable([sa[d]*factors[d][k] if x=='A' else
                                       sb[d]*factors[d][k] if x=='B' else x for k,x in v],d)
                               for d,v in enumerate(checks)):
                            out.append((''.join({1:'+',-1:'-',0:'0'}[x] for x in T),delta,ia,ib))
    return out
entries=[]
for row,line in enumerate((root/'data/survivors.txt').read_text().splitlines(),1):
    word=line.split()[1].upper()
    k=word.index('M')
    word=word[k+1:]+word[:k]
    if word.index('G')>word.index('K'):word=word[::-1]
    for gap in range(len(word)+1):
        w=word[:gap]+'q'+word[gap:]
        order=''.join(x for x in w if x in 'AGKBq')
        for signs in enumerate_order(w):
            entries.append((row,gap,w,order,*signs))
exp=['\t'.join(map(str,r)) for r in entries]
got=(root/'results/f_assignments.tsv').read_text().splitlines()[1:]
assert len(exp)==212 and sorted(exp)==sorted(got)
rows={r[0] for r in entries}
reps=[]
for item in DictReader((root/'data/orbits.tsv').read_text().splitlines(),delimiter='\t'):
    orbit=set(map(int,item['rows'].split(',')))
    if rows&orbit:
        assert orbit<=rows
        reps.append(int(item['representative']))
assert reps==[1,2,4,5,6,7,8,10]
print('Matched 212 full assignments, 36 placements and 30 rows.')
print('Representatives:',*reps)
