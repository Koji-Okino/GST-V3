"""Incidence among maximum endpoint families, with optional profile weights."""
from boxes import *
from fractions import Fraction
from itertools import chain
from decimal import Decimal,getcontext
getcontext().prec=18
w={int(k):v for k,v in load('parent/data/counts.json')['ordinary'].items()}
def mult(a):return prod(w[j] for j in a if j!=20)
def project(x,keys):
    return tuple(a for k in keys for a in x[k])
def family(ts):
    return {tuple(sorted(row)) for row in product(*ts)}
def conv(x,y):
    z=Counter()
    for a,i in x.items():
        for b,j in y.items():z[a*b]+=i*j
    return z
def main():
    _,fam,rows=compute(False)
    assert [project(x,groups) for x in fam]==[tuple(map(tuple,r)) for r in load('data/families.json')]
    mass=Counter({1:mult(old.FIXED)})
    counts=Counter({1:1})
    results={}
    signatures=[]
    for key,keys in [('A',A),('B',B),('C',C)]:
        seq=sorted({project(f,keys) for f in fam})
        masks=[family(x) for x in seq]
        assert len(set(map(frozenset,masks)))==len(seq)
        assert all(len(h)==weight(x) for h,x in zip(masks,seq))
        occurrences=Counter(chain.from_iterable(masks))
        freqs=Counter(occurrences.values())
        weights=Counter()
        for a,n in occurrences.items():weights[n]+=mult(a)
        counts=conv(counts,freqs)
        mass=conv(mass,weights)
        signatures.append([seq.index(project(x,keys)) for x in fam])
        results[key]=dict(families=len(seq),size=len(masks[0]),distinct=len(occurrences),
                          frequency=dict(freqs),intersection=[[len(a&b) for a in masks] for b in masks])
        print(key,len(seq),len(masks[0]),freqs)
    assert len(set(zip(*signatures)))==prod(t['families'] for t in results.values())==128
    assert counts=={1:58982400,2:13107200,3:6553600}
    assert sum(counts.values())==78643200 and sum(k*v for k,v in counts.items())==128*819200
    # A second calculation on individual products, without block decomposition.
    first=sum(prod(sum(w[j] for j in a) for a in project(x,groups)) for x in fam)*mult(old.FIXED)
    assert first==sum(k*v for k,v in mass.items())
    n6=load('parent/data/weighted.json')['totals']['6']
    ratio=Fraction(sum(mass.values()),n6)
    share=Fraction(sum(counts.values()),P['reduced_profiles'])
    out=dict(blocks=results,profiles_by_membership=dict(counts),profiles=sum(counts.values()),
             profile_fraction=str(share),six_bit_mass_by_membership=dict(mass),
             six_bit_mass=sum(mass.values()),labelled_fraction=str(ratio))
    emit('data/overlap.json',out)
    print('PASS union',out['profiles'],'profile share',share, float(share))
    print('Six-bit share',ratio,'=',Decimal(ratio.numerator)/Decimal(ratio.denominator))
    print('Six-bit union mass',format(Decimal(sum(mass.values())),'.10E'))
if __name__=='__main__':main()
