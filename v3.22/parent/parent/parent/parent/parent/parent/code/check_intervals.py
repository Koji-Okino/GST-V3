"""Additional tests of the weighted intervals. No binary is needed."""
from select_cover import profile, total, old, weight
from random import Random

def main():
    n=total(6)
    r=Random(25107710)
    size=old.size()
    seen=set()
    for i in range(1000):
        pos=r.randrange(n)
        labels,offset=profile(pos)
        j=old.rank(labels+[20])
        seen.add(j)
        assert sorted(labels+[20])==old.unrank(j)
        a=pos-offset
        m=weight(labels)
        assert a<=pos<a+m and 0<=a<=a+m-1<n
        assert profile(a)==(labels,0) and profile(a+m-1)==(labels,m-1)
        if j:
            prev,t=profile(a-1)
            assert t+1==weight(prev) and sorted(prev+[20])==old.unrank(j-1)
        else:assert not a
        if j+1<size:
            nxt,t=profile(a+m)
            assert t==0 and sorted(nxt+[20])==old.unrank(j+1)
        else:assert a+m==n
    print('PASS 1000 weighted interval samples, both endpoints and adjacent intervals')
    print('Distinct v3.15 profiles sampled',len(seen))
if __name__=='__main__':main()
