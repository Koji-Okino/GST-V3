"""Recover one selected endpoint per shape, plus extreme and invalid inputs."""
from select_cover import *
from random import Random
def validate(row,x):
    L=x['width']
    assert len(x['records'])==65+int(L>6)
    n=0
    for obj in reversed(x['records']):
        a=obj['alternatives']
        j=obj['chosen_id']
        n=n*len(a)+a.index(j)
        assert bad[a]==violations(obj['source_labels'],L)
        assert V[j]==violations(obj['endpoint_labels'],L)<=bad[a]
        assert a==endpoints(bad[a])
    assert n==x['index']
    assert x['endpoint_violations']==sum(len(V[o['chosen_id']]) for o in x['records'])
    assert len(set(o['chosen_id'] for o in x['records']))==len(x['records'])
    assert x['source_violations']==six_cost(row)+int(L>6)

def main():
    rng=Random(25107725)
    for i,g in enumerate(sorted(by_shape())):
        row=choose(factors=g)
        assert shape(row)==g
        j=rng.randrange(prod(g))
        x=select(row,j,6+i%4)
        validate(row,x)
        assert x['degree']==prod(g)
        assert x['v315_profile']==old.rank(list(old.FIXED)+[r['chosen_id'] for r in x['records'][:19]])
    for d in load('data/upper.json')['upper_spectrum']:assert weight(choose(degree=d))==d
    print('PASS 1225 shape selections and all 158 degree requests')
    for i in range(128):
        row=choose(family=i)
        for j in [0,819199]:
            x=select(row,j,6+(i%3))
            validate(row,x)
    print('PASS both endpoints of all 128 families and 256 label checks')
    for L,d in [(6,819200),(7,125),(8,1)]:
        row=choose(degree=d)
        x=select(row,d//2,L)
        validate(row,x)
        emit('examples/width%d.json'%L,x)
    t=choose(family=0)
    invalid=[lambda:choose(degree=0),lambda:choose(degree=7),lambda:choose(degree=819201),
             lambda:choose(factors=[1]),lambda:choose(factors=[6,6]),lambda:choose(family=-1),
             lambda:choose(family=128),lambda:select(t,-1,6),lambda:select(t,819200,6),
             lambda:select(t,0,5)]
    for fn in invalid:
        try:fn()
        except ValueError:continue
        raise AssertionError('Invalid input accepted')
    print('PASS 10 rejected inputs')
if __name__=='__main__':main()
