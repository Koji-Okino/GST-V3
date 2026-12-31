"""Additional sign and coefficient checks. Exercise deliberate failures in memory."""
import limit
import csv,json
from itertools import product
from copy import deepcopy
import square as sq, square_end as se
from graph import words,reflect,STAGES
from functools import reduce
from math import gcd

def rejects(f,*args):
    try:f(*args)
    except AssertionError:return 1
    raise AssertionError("corruption went undetected")

def main():
    data=sq.DATA
    with (data/'f_assignments.tsv').open(encoding='ascii') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    first=json.loads((data/'square.json').read_text('ascii'))
    last=json.loads((data/'square_end.json').read_text('ascii'))
    assert sq.D==__import__('f_support').TABLE
    assert sq.DIR==__import__('f_support').DIR
    assert {r['delta'] for r in rows}=={'-1','1'}
    # In the qAGKB order the nonzero block values at q,a,0,1,b have
    # signs +,+,+,-,-. At a and b recover the singleton data directly.
    q='qAGKB'
    signs=(1,1,1,-1,-1)
    def sgn(word,i):
        assert q[i] not in word
        return (-1)**sum(c in word for c in q[i+1:])
    from f_support import singleton_rows
    def cofac(h,i):
        word,v,m,r=sq.D[h]
        y=q[i]
        if y in 'AB':
            k=0 if y=='A' else 4
            lhs=singleton_rows(sq.DIR[y],signs[i])[k][list(sq.D).index(h)]
        elif i==0 and y in word:
            word=word.replace('q','')
            lhs=-1
        else:
            lhs=sq.sign(sq.dot(sq.DIR[y],v)-m)*signs[i]
        return lhs*r*sgn(word,i)
    assert [cofac(h,4) for h in 'rsUV']==[-1,-1,1,1]
    assert cofac('v',2)==-1
    for h,ind,x in [('d',[0,1,2,3,4],-1),('X',[0,1,3,4],1),('P',[0,1,3,4],1)]:
        assert all(cofac(h,i)==x for i in ind),h
    w,v=sq.PROJ['S1']
    assert all(sq.sign(sq.dot(sq.DIR[q[i]],v))*signs[i]*sgn(w,i)==1 for i in (0,1,2))
    assert sgn('JLI',3)==1
    print('The cofactor table, indicators and last-case sign lists agree.')
    eq,gt=se.base()
    changed=dropped=0
    for stage,certs in enumerate((first,last),1):
        sizes=[];big=[]
        for i,c in enumerate(certs):
            if c is None:continue
            if stage==1:
                test=sq.verify
                sys=rows[i]
            else:
                test=se.verify
                extra,weak=se.extra(list(product((-1,1),repeat=4))[i])
                sys=(eq,gt+extra,weak)
            test(sys,c)
            coeff=[a for group in c for j,a in group]
            sizes.append(len(coeff))
            big.append(max(map(abs,coeff)))
            for g,G in enumerate(c):
                if not G:continue
                d=deepcopy(c)
                d[g][0][1]*=2
                changed+=rejects(test,sys,d)
            d=deepcopy(c)
            d[1]=[]
            dropped+=rejects(test,sys,d)
        print('Stage',stage,'certificates',len(sizes),'entries',sum(sizes),'max length',max(sizes),'max absolute coefficient',max(big))
    assert changed==464 and dropped==224
    print('Mutations detected: coefficients',changed,'deleted strict parts',dropped)
    groups=[set(STAGES),{'111212222','111222212'},{'112212122','112212221'},{'112222211'}]
    groups=[g|{reflect(w) for w in g} for g in groups]
    assert list(map(len,groups))==[9,4,3,1]
    assert set.union(*groups)=={r['motion_ABFHIJLNO'] for r in words()}
    assert len({w for w in groups[0] if w[2]=='1'})==2
    print('Disjoint movement counts 9 + 4 + 3 + 1 = 17; two duplicate square exclusions counted once.')
if __name__=='__main__':main()
