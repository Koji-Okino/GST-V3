"""Five distinct conjugate pairs among the fourteen minimum profiles."""
import limit
from five171 import root, labels, combinations, DictReader, Counter
from itertools import permutations
P = [s.split()[0] for s in (root/'data/minimum163.txt').read_text('ascii').splitlines()]
# At real multiplicity two there are eight conjugate pairs counted with multiplicity.
# A split of weight at most three can carry only one such pair.
assert len(set(P)) == len(P) == 14
for profile in P:
    weight = dict(zip(labels, map(int,profile), strict=True))
    assert max(weight.values()) <= 3 and sum(weight.values()) == 18
    assert sum(v % 2 for v in weight.values()) == 2
    assert sum(v//2 for v in weight.values()) == 8
    assert all(len(s)==2 for s,v in weight.items() if v>=2)
with (root/'results/five171.tsv').open(encoding='ascii',newline='') as f:
    bounds={(r['profile'],tuple(sorted(r['observed'].split(',')))):int(r['bound'])
            for r in DictReader(f,delimiter='\t') if r['profile'] in P}
assert len(bounds)==784
group=[dict(zip('12345',q)) for q in permutations('12345')]
def action(p,s):
    return ''.join(sorted(p[i] for i in s))
def move(p,S):
    return tuple(sorted(action(p,s) for s in S))
def image(p,profile):
    w={action(p,s):v for s,v in zip(labels,profile,strict=True)}
    return ''.join(w[s] for s in labels)
best={}
for (profile,O),bound in bounds.items():
    for p in group:
        key=(image(p,profile),move(p,O))
        best[key]=min(bound,best.get(key,bound))
sums=Counter()
for (profile,O),bound in best.items():
    sums[O]+=bound
assert sum(sums.values())%120==0
reps={}
for S in combinations(labels[5:],5):
    assert sum(all(action(p,s)==s for s in S) for p in group)==1
    rep=min(move(p,S) for p in group)
    assert sums[S]==sums[rep]
    reps[rep]=sums[S]
print('Five labelled pair directions, unknown profile')
for S,b in sorted(reps.items()):
    print(','.join(S),b)
print('Maximum',max(sums.values()))
print('Unmatched quadratics modulo relabelling',sum(sums.values()))
