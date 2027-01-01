"""Verify the seven updates preceding the observation experiment."""
import numpy as np
from check import step,inputs
from forecast import start,put

def precursor(q,D):
    a=[0]*120
    put(a,0,'60103')
    put(a,10,'30205')
    i=-9
    for b,gap in zip(q,D+(0,)):
        put(a,i,{1:'60103',2:'50203',4:'30405'}[b])
        i-=gap
    assert sum(x.bit_count() for x in a)==5*(len(q)+2)
    assert all(''.join(map(str,(a[(k+j)%120] for j in range(4)))) not in ['7007','0770'] for k in range(120))
    return a
def check():
    pairs=[(q,D) for q,D in inputs(120) if not D or (D[0]>=44 and sum(D)<=88)]
    assert len(pairs)==187
    a=np.array([precursor(q,D) for q,D in pairs],dtype='uint8')
    for _ in range(7):a=step(a)
    target=np.array([start(120,q,D) for q,D in pairs],dtype='uint8')
    assert np.array_equal(np.roll(a,-4,axis=1),target)
    print('PASS 187 seed inputs, seven updates, 22440 output columns')
if __name__=='__main__': check()
