"""Construct an origin and select a reduced profile by a zero-based index."""
import argparse
from construct import *

@cache
def by_shape():return recipes()
@cache
def by_family():return [tuple(map(tuple,t)) for t in load('data/families.json')]
def choose(degree=None, factors=None, family=None):
    if sum(v is not None for v in [degree,factors,family])!=1:
        raise ValueError('Specify exactly one of degree, shape or family')
    if family is not None:
        if not 0<=family<len(by_family()):raise ValueError('Family index out of range')
        return by_family()[family]
    if factors is not None:
        g=tuple(sorted(factors))
        if g not in by_shape():raise ValueError('Unattainable shape')
        return by_shape()[g][1]
    for g in sorted(by_shape()):
        if prod(g)==degree:return by_shape()[g][1]
    raise ValueError('Unattainable degree')

def select(row,pos,L):
    if L<6 or not 0<=pos<weight(row):raise ValueError('Width or index out of range')
    # A wider witness uses high zeros, with ID 20 added unchanged.
    sides=list(row)+fixed+([(20,)] if L>=7 else [])
    records=[]
    rem=pos
    for a in sides:
        rem,digit=divmod(rem,len(a))
        j=a[digit]
        records.append(dict(alternatives=a,chosen_id=j,source_labels=labels[a],
                            endpoint_labels=labels[(j,)]))
    assert not rem
    ids=[v['chosen_id'] for v in records]+([20] if L==6 else [])
    p=old.rank(ids)
    assert old.unrank(p)==sorted(ids)
    return dict(width=L,degree=weight(row),shape=shape(row),index=pos,v315_profile=p,
                source_violations=sum(len(bad[a]) for a in sides),
                endpoint_violations=sum(len(V[j]) for j in ids)-int(L==6),records=records)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    a=parser.add_mutually_exclusive_group(required=True)
    a.add_argument('--degree',type=int)
    a.add_argument('--shape',nargs='*',type=int,help='Nontrivial factors, empty for degree 1')
    a.add_argument('--family',type=int,help='Maximum family number from 0 through 127')
    parser.add_argument('--width',type=int,default=6)
    parser.add_argument('--index',default='0',help='A nonnegative integer or last')
    p=parser.parse_args()
    try:
        row=choose(p.degree,p.shape,p.family)
        n=weight(row)
        pos=n-1 if p.index=='last' else int(p.index)
        print(json.dumps(select(row,pos,p.width),indent=2))
    except ValueError as exc:parser.error(str(exc))
if __name__=='__main__':main()
