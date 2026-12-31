"""Check the additional label search using only the stored finite data."""
from construct import samples, violations, V, load
alt=load('discovery/alternative_labels.json')
assert len(alt)==len(samples)==33
for a,b in zip(samples,alt):
    assert a['ids']==b['ids'] and a['failures']==b['failures']
    v=violations(b['labels'])
    assert sorted(v)==b['failures']
    assert [i for i,w in enumerate(V) if w<=v]==b['ids']
    assert a['labels']!=b['labels']
print('PASS 33 alternative assignments with the same violations and reduced IDs')
