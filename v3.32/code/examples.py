"""Examples covering the three exact location classes and all twenty local pairs."""
from realize import *

def build():
    requests=[]
    for i,pair in enumerate(UNIVERSAL):requests.append((f'pair_{i:02}',(14,22,14,5,0),3,pair))
    for t,rs in [((14,26,14,1,0),[3]),((14,24,14,3,0),[3,7]),((14,22,14,5,0),[3,7,15,17]),((20,21,20,0,0),[3])]:
        for r in rs:requests.append((('matching_profile_20_21_20_0_0' if t==(20,21,20,0,0) else f'profile_{t[1]}_record_{r}'),t,r,(497,2,139)))
    out=[]
    for name,t,r,pair in requests:
        answer=realize(t,pair,r);assert answer['status']=='realized'
        out.append(dict(name=name,**answer))
    assert len(out)==28
    return out

if __name__=='__main__':
    (ROOT/'examples/histories.json').write_text(json.dumps(build(),indent=1,sort_keys=True)+'\n')
