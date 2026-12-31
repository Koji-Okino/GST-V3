"""Combined cyclic and sector certificates, over the integers."""
from itertools import product
from collections import Counter
from math import gcd
import json
from three121 import refined, DATA

def triple_products(hidden,mask):
    """Nonnegative products of one endpoint slack in each chart.
    The product of all three root sums is reduced with the cyclic identity."""
    for name,sector in zip(hidden,mask):
        if sector==-1:continue
        # A slack is a + b U, stored as (a,b).
        axes=[]
        for h in range(3):
            case=(h-sector)%3 if sector!=3 else 3
            axes.append([[(0,-1)],[(-2,1)],[(0,1),(2,-1)],[(0,1),(2,-1)]][case])
        for forms in product(*axes):
            (a,b),(c,d),(e,f)=forms
            triple=b*d*f
            result={():a*c*e+4*triple}
            lin=[b*c*e,a*d*e,a*c*f]
            quad=[b*d*e,a*d*f,b*c*f]
            for h in range(3):
                result[((h,name),)]=lin[h]-2*triple
                result[((h,name),((h+1)%3,name))]=quad[h]+triple
            yield result

def check_word(w,d,mask,cert):
    # Keep the same within-group numbering as the cyclic tests of v3.121.
    poles=[c for c in w.upper() if c in d]
    assert len(poles)==len(set(poles))==3
    groups=[[],[],[]]
    for h in range(3):
        q,r,s=(poles[(h+j)%3] for j in range(3))
        marks=[i for i,c in enumerate(w.upper()) if c not in (q,r)]
        hidden=[c for c in 'FHIJLNO' if c not in w.upper()]
        labels=marks+hidden+['T']
        for parts,rows in zip(groups,refined(w,d,q,r,mask,True)):
            parts.extend((h,labels,w.upper().index(s),row) for row in rows)
    strict,weak,equal=groups
    first=len(strict)+len(weak)
    weak.extend(triple_products(hidden,mask))
    stop=len(strict)+len(weak)
    allrows=strict+weak+equal
    assert cert and gcd(*(v for i,v in cert))==1
    assert cert[0][0]<len(strict)
    prev=-1
    total=Counter()
    for idx,weight in cert:
        assert type(idx)==type(weight)==int and weight and prev<idx<len(allrows)
        assert weight>0 or idx>=len(strict)+len(weak)
        prev=idx
        if isinstance(allrows[idx],dict):
            for key,a in allrows[idx].items():total[key]+=weight*a
            continue
        h,labels,third,row=allrows[idx]
        for k,a in enumerate(row):
            if not a:continue
            i,j=divmod(k,len(labels))
            x,y=labels[i],labels[j]
            # Third pole is 1 in the first chart, 0 before the second translation.
            lhs=() if x==third else ((h,x),)
            if y!=third:
                total[lhs+(((h+1)%3,y),)]+=a*weight
            shift=9 if y=='T' else 2 if y in hidden else 1
            total[lhs]-=a*shift*weight
    assert not any(total.values())
    return any(first<=k<stop for k,v in cert)

def run():
    def load(name):return json.loads((DATA/(name+'.json')).read_text('ascii'))
    remaining=set(map(tuple,load('three_left')))
    assert len(remaining)==18
    largest=total=ncases=0
    for i,w,d,leaves in load('cyclic122'):
        remaining.remove((i,w,d))
        n=len(set('FHIJLNO')-set(w.upper()))
        assignments=set(product(range(4),repeat=n))
        cubic=0
        for mask,cert in leaves:
            assert len(mask)==n and all(type(x)==int and -1<=x<=3 for x in mask)
            block=set(product(*(range(4) if x<0 else [x] for x in mask)))
            assert block<=assignments
            assignments-=block
            cubic+=check_word(w,d,mask,cert)
            total+=1
            ncases+=len(block)
            largest=max(largest,max(abs(v) for j,v in cert))
        assert not assignments
        print(i,w,d,'identities',len(leaves),'assignments',4**n,'using triple products',cubic)
    print('Joint sector identities',total,'assignments',ncases,'largest multiplier',largest)
    print('Remaining',len(remaining))
    for rec in sorted(remaining):print(*rec)
    return remaining

if __name__=='__main__':run()
