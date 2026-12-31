"""Check all polynomial coefficients, the exact constant and the free choices."""
from aggregate import *
from fractions import Fraction
def main():
    # Both sides have degree at most six after dividing by q^39.
    for q in range(1,8):
        left=sum((v*q**(6-p)*(q-1)**p) for p,t,v in C['exception'])
        right=2**64*(q-1)*(2*q-1)**2*(52*q-11)*(39*q*q-17*q+2)
        assert left==right
    assert [n for p,t,n in C['exception']]==[2**64*m for m in (984,2765,2803,1269,269,22)]
    assert factor(7)==2**3030*3**3*31**2
    assert all(factor(b)==2**64*q**2964*(q-1)*(2*q-1)**2*(52*q-11)*(39*q*q-17*q+2)
               for b in range(7,14) for q in [1<<(b-6)])
    units=total(6)>>4308
    assert units%2==1 and units<<4308==total(6) and len(str(units))==190
    simple=[k for k in order if all(all(m>>j&1 for j in P['essential_indices']) for m in old.FAIL[k])]
    assert simple==['Q14','J79','J62a','Q7','Q18','Q20']
    assert prod(len(old.G[k]) for k in simple)==4992
    assert 4992*458344==P['reduced_profiles']
    assert old.FAIL['Q14']==[old.ALLMASK,old.ALLMASK^(1<<28)^(1<<30)]
    z=state()[0]
    assert [j for j in z if z[j]==max(z.values())]==[226]
    oldcoef=P['total_cost']
    assert [int(j) for j in oldcoef if oldcoef[j]==max(oldcoef.values())]==[230]
    assert Fraction(z[215],total(6))==Fraction(215933152374775338048,260067385396792369845560791)
    assert {w[i] for i in E['best_new_records'] if 5 in V[i]}=={16270028273011824525312}
    assert {w[i] for i in E['best_new_records'] if 63 in V[i]}=={9297159013149614014464}
    print('PASS degree-six identity and widths 7 through 13, 7-bit multiplier 2^3030 * 3^3 * 31^2')
    print('PASS six free groups, 4992 * 458344, modes and the least-cost fraction')
    print('Six-bit total divided by 2^4308')
    print(units)
if __name__=='__main__':main()
